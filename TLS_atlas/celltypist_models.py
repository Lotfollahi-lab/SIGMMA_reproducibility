"""Which CellTypist models am74 actually ran, in what order, and which can call B/T/plasma.

THREE THINGS THIS SETTLES, all of them previously "ask am74".

1. WHICH MODELS, AND IN WHAT ORDER. `norm_annot.py` lists 58 models but every shard summary
   says `n_models=49`. The nine missing ones are not arbitrary: `select_valid_models()` keeps
   models whose feature list overlaps the shard's panel by >= 100 genes, and then

       overlaps = sorted(overlaps, key=lambda x: x[1], reverse=True)

   sorts them by overlap DESCENDING. So the column order is not the MODEL_NAMES order, and it
   is not even the same between shards, because each shard has a different panel. It is fully
   reproducible though: recompute the overlap and re-sort. That is what this does.

2. WHY `celltypist_label` IS NUMERIC STRINGS. With `majority_voting=True`, CellTypist's
   `predicted_labels` is a three-column DataFrame (`predicted_labels`, `over_clustering`,
   `majority_voting`), not a Series. `aggregate_labels()` sets `s.name = model_name` on a
   DataFrame, which does nothing, then concatenates - giving 49 x 3 = 147 columns under three
   repeating names. The consensus is then

       final_labels = labels_df.mode(axis=1)[0]

   taken across all 147, so it includes 49 columns of `over_clustering` CLUSTER IDS. Integer
   cluster ids collide across models far more readily than cell type names drawn from 49
   different vocabularies, so the mode is almost always a cluster id. That is the whole
   explanation for 526 categories of '0', '1', '16'.

3. WHY `celltypist_agreement` IS 0.3333 EVERYWHERE. Same cause. The winning value appears in
   the 49 `over_clustering` columns out of 147 total: 49/147 = 0.3333 exactly.

CONSEQUENCE: `celltypist_label` and `celltypist_agreement` in the annotated h5ads are
artefacts and must not be used for anything. The recoverable signal is in the labels csv, in
the 49 `predicted_labels` columns, which this script can finally name.

  python celltypist_models.py --shard <shard.h5ad> --out celltypist/models
"""
import argparse
import re
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

# am74's list and thresholds, copied so this script does not depend on reading their file.
MIN_GENES = 100
MODEL_NAMES = [
    "Immune_All_Low.pkl", "Immune_All_High.pkl", "Adult_COVID19_PBMC.pkl",
    "Adult_CynomolgusMacaque_Hippocampus.pkl", "Adult_Human_MTG.pkl",
    "Adult_Human_PancreaticIslet.pkl", "Adult_Human_PrefrontalCortex.pkl",
    "Adult_Human_Skin.pkl", "Adult_Human_Vascular.pkl", "Adult_Mouse_Gut.pkl",
    "Adult_Mouse_OlfactoryBulb.pkl", "Adult_Pig_Hippocampus.pkl",
    "Adult_RhesusMacaque_Hippocampus.pkl", "Adult_cHSPCs_Illumina.pkl",
    "Adult_cHSPCs_Ultima.pkl", "Autopsy_COVID19_Lung.pkl",
    "COVID19_HumanChallenge_Blood.pkl", "COVID19_Immune_Landscape.pkl",
    "Cells_Adult_Breast.pkl", "Cells_Fetal_Lung.pkl", "Cells_Human_Tonsil.pkl",
    "Cells_Intestinal_Tract.pkl", "Cells_Lung_Airway.pkl", "Developing_Human_Brain.pkl",
    "Developing_Human_Gonads.pkl", "Developing_Human_Hippocampus.pkl",
    "Developing_Human_Organs.pkl", "Developing_Human_Thymus.pkl",
    "Developing_Mouse_Brain.pkl", "Developing_Mouse_Hippocampus.pkl",
    "Fetal_Human_AdrenalGlands.pkl", "Fetal_Human_Pancreas.pkl",
    "Fetal_Human_Pituitary.pkl", "Fetal_Human_Retina.pkl", "Fetal_Human_Skin.pkl",
    "Healthy_Adult_Heart.pkl", "Healthy_COVID19_PBMC.pkl", "Healthy_Human_Liver.pkl",
    "Healthy_Mouse_Liver.pkl", "Human_AdultAged_Hippocampus.pkl",
    "Human_Colorectal_Cancer.pkl", "Human_Developmental_Retina.pkl",
    "Human_Embryonic_YolkSac.pkl", "Human_Endometrium_Atlas.pkl", "Human_IPF_Lung.pkl",
    "Human_Longitudinal_Hippocampus.pkl", "Human_Lung_Atlas.pkl", "Human_PF_Lung.pkl",
    "Human_Placenta_Decidua.pkl", "Lethal_COVID19_Lung.pkl", "Mouse_Dentate_Gyrus.pkl",
    "Mouse_Isocortex_Hippocampus.pkl", "Mouse_Postnatal_DentateGyrus.pkl",
    "Mouse_Whole_Brain.pkl", "Nuclei_Lung_Airway.pkl", "PaediatricAdult_COVID19_Airway.pkl",
    "PaediatricAdult_COVID19_PBMC.pkl", "Pan_Fetal_Human.pkl",
]

# THESE COUNTS ARE A LOWER BOUND, and were wrong once already. The first version reported
# 1 B class for Cells_Human_Tonsil.pkl, a 117-type germinal-centre atlas whose B compartment
# is most of the model - because it spells B cells as NBC, MBC, csMBC, ncsMBC, GCBC, DZ, LZ,
# PB and PC, and not one of those contains the token "B cell". Third time this session that
# keyword matching over someone else's vocabulary produced a confident wrong number
# (segmentation_method matching CD45; the CTCL lymphoid total at 9.75% against 32.45%).
#
# So: use these counts to SHORTLIST, never to conclude. --dump prints whole vocabularies for
# a human to read, which is the only thing that has worked.
RX = {
    # Abbreviations added after the tonsil miss: NBC/MBC/GCBC/PB are how a germinal-centre
    # atlas actually names its B cells, and DZ/LZ are the dark and light zones of one.
    "B":      re.compile(r"\bB[ _-]?cells?\b|germinal|follicular B|memory B|naive B|"
                         r"\bGC[ _-]?B\b|plasmablast|\bpro-?B\b|\bpre-?B\b|"
                         r"\bN?cs?MBCs?\b|\bNBC\b|\bGCBC\b|\bPB\b|\bDZ\b|\bLZ\b|"
                         r"\bpreGC\b", re.I),
    "plasma": re.compile(r"plasma\s*cell|\bplasma\b|\bPCs?\b|Ig[ADGM]\+", re.I),
    # The stroma that DEFINES a follicle. If a model cannot call FDCs it cannot tell an
    # organised follicle from a dense infiltrate, which is the D37 question.
    "FDC_Tfh": re.compile(r"\bFDC\b|\bMRC\b|\bFRC\b|Tfh|\bTfr\b", re.I),
    "T":      re.compile(r"\bT[ _-]?cells?\b|\bCD4\b|\bCD8\b|\bTreg\b|\bTfh\b|\bTh[0-9]+\b|"
                         r"\bTem\b|\bTcm\b|\bMAIT\b|\bgamma-?delta\b", re.I),
    "NK_ILC": re.compile(r"\bNK\b|\bILC\b|natural killer", re.I),
}


def var_names(path):
    """Gene names, honouring anndata's `_index` attribute.

    These shards store them under `var/gene`, not `var/_index`; the key is named by
    `f["var"].attrs["_index"]`. Guessing a fixed list of key names fails here.
    """
    with h5py.File(path, "r") as f:
        var = f["var"]
        key = var.attrs.get("_index", "_index")
        key = key.decode() if isinstance(key, bytes) else str(key)
        for k in (key, "_index", "gene", "gene_ids", "features"):
            if k in var:
                v = var[k][:]
                return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in v])
        raise KeyError(f"no var index in {path}; var holds {list(var.keys())}")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--shard", default="/lustre/scratch126/cellgen/lotfollahi/am74/"
                                      "merged_expression_from_corpus110m_commongenes/"
                                      "shard_00004.h5ad")
    p.add_argument("--out", default=None)
    p.add_argument("--dump", default=None,
                   help="comma-separated model names whose FULL vocabulary to print. The "
                        "counts above only shortlist; this is what you actually read.")
    a = p.parse_args()

    from celltypist import models          # imported late: it may download on first use

    genes = set(var_names(a.shard))
    print(f"{Path(a.shard).name}: {len(genes):,} genes\n")

    rows = []
    for n in MODEL_NAMES:
        try:
            m = models.Model.load(model=n)
        except Exception as e:                                  # mouse/pig models, absent files
            print(f"  !! could not load {n}: {str(e)[:70]}")
            continue
        ct = [str(c) for c in m.cell_types]
        ov = len(genes & set(str(x) for x in m.features))
        hits = {k: [c for c in ct if rx.search(c)] for k, rx in RX.items()}
        # plasma matches inside B's plasmablast; keep them distinct for counting
        hits["B"] = [c for c in hits["B"] if c not in hits["plasma"]]
        rows.append({
            "model": n, "overlap": ov, "used": ov >= MIN_GENES, "n_types": len(ct),
            **{f"n_{k}": len(v) for k, v in hits.items()},
            **{f"{k}_labels": " | ".join(v[:6]) for k, v in hits.items()},
        })

    df = pd.DataFrame(rows)
    # Reproduce am74's ordering exactly: descending overlap, stable in MODEL_NAMES order.
    df = df.sort_values("overlap", ascending=False, kind="stable").reset_index(drop=True)
    used = df[df["used"]].reset_index(drop=True)
    used.insert(0, "col_block", range(1, len(used) + 1))

    print(f"{len(used)} of {len(df)} models pass the >= {MIN_GENES} gene overlap filter.")
    print("Their order below IS the column order in the labels csv: block k covers columns "
          f"{3}k-1, {3}k, {3}k+1 (predicted_labels, over_clustering, majority_voting).\n")

    cols = ["col_block", "model", "overlap", "n_types", "n_B", "n_plasma", "n_T", "n_NK_ILC"]
    print(used[cols].to_string(index=False))

    print("\n\nBEST MODELS FOR B / PLASMA / T, among those actually used:")
    rank = used[(used.n_B > 0) & (used.n_T > 0)].copy()
    rank["score"] = rank.n_B + rank.n_plasma + rank.n_T
    rank = rank.sort_values(["n_B", "score"], ascending=False)
    for _, r in rank.head(10).iterrows():
        print(f"\n  [{r.col_block:>2}] {r.model}  ({r.n_types} types, overlap {r.overlap})")
        print(f"        B      ({r.n_B}): {r.B_labels}")
        print(f"        plasma ({r.n_plasma}): {r.plasma_labels}")
        print(f"        T      ({r.n_T}): {r.T_labels}")

    if a.dump:
        for n in a.dump.split(","):
            m = models.Model.load(model=n.strip())
            ct = sorted(str(c) for c in m.cell_types)
            print(f"\n\n=== FULL VOCABULARY: {n.strip()} ({len(ct)} types) ===")
            print(", ".join(ct))

    if a.out:
        Path(a.out).parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(f"{a.out}_all.csv", index=False)
        used.to_csv(f"{a.out}_used.csv", index=False)
        print(f"\nwrote {a.out}_used.csv")


if __name__ == "__main__":
    main()
