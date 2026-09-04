"""Build the niche x (cell type, state) composition matrix that archetypes cluster on.

The TERRA Fig. 6 feature, and one deliberate departure from it.

THEIRS: for each niche and each cell-type category, the fraction of THAT CATEGORY'S cells
in the niche assigned to each of its states. Normalised within cell type, so the features
sum to one per category and are independent of how abundant the category is. That is what
makes a kidney niche comparable to a lung niche.

OURS ADDS A DENSITY BLOCK, because the within-cell-type normalisation throws abundance
away. For macrophages that is fine. For lymphoid aggregates it is not: aggregation IS
density, and a niche whose lymphocytes are 3% of cells would otherwise be indistinguishable
from one where they are 40%, given the same state mix. The two blocks are written
separately so the ablation (state-only, TERRA-like, vs state+density) is one flag.

Missing is not absent. A category below --min-cells in a niche is written as NaN, never 0,
so that a coarse or unresolved annotation cannot masquerade as a genuinely empty
compartment (D30: adrenocortical never looked for B cells; skin looked and found 80).

  python archetype_features.py --cells cells.parquet --out archetype/features
"""
import argparse

import numpy as np
import pandas as pd

import tls_common as tc
from celltype_map import CROSS_ORGAN, load_map


def _in(path):
    """Absolute paths as given; relative resolved under out_root, since cell_tile_join.py
    writes through tc.out_path onto lustre while the code runs from the checkout on NFS."""
    return str(path) if str(path).startswith("/") else str(tc.resolve(str(path)))

# Columns expected on the per-cell table: one row per annotated cell.
NEEDED = ["cell_id", "tissue", "section", "niche", "source_label"]


def map_cells(cells, m):
    """Attach category + resolution from CELLTYPE_MAP, per (tissue, source_label)."""
    key = m.set_index(["tissue", "source_label"])[["category", "resolution"]]
    out = cells.join(key, on=["tissue", "source_label"])
    lost = out.category.isna()
    if lost.any():
        miss = (cells[lost.values].groupby(["tissue", "source_label"]).size()
                .sort_values(ascending=False))
        raise SystemExit(
            f"{lost.sum():,} cells carry labels absent from the map:\n{miss.head(20)}\n"
            "Add them to docs/CELLTYPE_MAP.tsv — an unmapped label is an invisible hole "
            "in every niche it appears in.")
    return out


def state_block(cells, min_cells):
    """niche x (category, state) fractions, normalised within category. NaN where unseen."""
    fine = cells[cells.resolution == "fine"]
    n = (fine.groupby(["niche", "category", "state"], observed=True).size()
         .rename("n").reset_index())
    tot = n.groupby(["niche", "category"], observed=True)["n"].transform("sum")
    n["frac"] = n.n / tot
    n.loc[tot < min_cells, "frac"] = np.nan          # too few cells to describe a mix
    w = n.pivot_table(index="niche", columns=["category", "state"], values="frac")

    # A category present in the niche but with no fine label gives no state information;
    # a category genuinely absent gives none either. Both stay NaN, and are only filled
    # with zeros at the very end, once we know which niches to keep.
    return w.sort_index(axis=1)


ASSIGNABLE_EXTRA = ["epithelial", "tumour", "neural", "other"]


def density_block(cells, min_cells):
    """Our addition: abundance and organisation, the axes TERRA's normalisation removes.

    Fractions are over ASSIGNABLE cells, not all cells. A label nobody could resolve is not
    evidence about composition, and leaving it in the denominator silently deflates every
    category: skin's `Nonspecific` is 9.9% of its cells, ccRCC's `Unknown` 5.8%, and an
    adrenocortical-style broad annotation would be a third. The unassignable share is kept
    as its own feature instead, so a niche built mostly of unlabelled cells is visible
    rather than merely diluted.
    """
    keep = CROSS_ORGAN + ASSIGNABLE_EXTRA
    tot = cells.groupby("niche", observed=True).size().rename("n_cells")
    assignable = (cells[cells.category.isin(keep)]
                  .groupby("niche", observed=True).size()
                  .reindex(tot.index, fill_value=0).rename("n_assignable"))
    cat = (cells.groupby(["niche", "category"], observed=True).size()
           .unstack(fill_value=0).reindex(columns=CROSS_ORGAN, fill_value=0))
    frac = cat.div(assignable.replace(0, np.nan), axis=0)

    d = pd.DataFrame(index=frac.index)
    for c in CROSS_ORGAN:
        d[f"frac_{c}"] = frac[c]
    lymph = frac[["B", "T", "plasma"]].sum(axis=1)
    d["frac_lymphoid"] = lymph
    # B:T is the follicle-vs-T-zone axis. Undefined without T, not zero.
    d["logit_B_over_T"] = np.log1p(cat["B"]) - np.log1p(cat["T"])
    d.loc[(cat["B"] + cat["T"]) < min_cells, "logit_B_over_T"] = np.nan
    d["frac_plasma_of_lymphoid"] = (frac["plasma"] / lymph.replace(0, np.nan))
    d["frac_unassignable"] = 1 - (assignable / tot)
    d["n_cells"] = tot
    d["n_assignable"] = assignable
    return d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cells", required=True,
                    help="per-cell parquet/tsv: cell_id, tissue, section, niche, "
                         "source_label, state")
    ap.add_argument("--map", default="docs/CELLTYPE_MAP.tsv")
    ap.add_argument("--min-cells", type=int, default=10,
                    help="cells of a category needed in a niche before its state mix is "
                         "described at all (TERRA used 10)")
    ap.add_argument("--min-niche-cells", type=int, default=2500,
                    help="TERRA's niche size floor")
    ap.add_argument("--min-lymphoid", type=int, default=30,
                    help="B+T+plasma cells needed for a niche to be aggregate-enriched. "
                         "The lymphoid analogue of TERRA's 30-macrophage floor")
    ap.add_argument("--out", default="archetype/features")
    a = ap.parse_args()

    cp = _in(a.cells)
    cells = (pd.read_parquet(cp) if cp.endswith(".parquet")
             else pd.read_csv(cp, sep="\t"))
    missing = [c for c in NEEDED if c not in cells.columns]
    if missing:
        raise SystemExit(f"--cells lacks {missing}; has {list(cells.columns)}")
    if "state" not in cells.columns:
        cells["state"] = cells.source_label       # so the feature name carries the donated word      # no sub-clustering yet: label IS the state
        print("  no `state` column — using source_label, so states are as fine as the "
              "donated vocabulary and no more")

    cells = map_cells(cells, load_map(a.map))
    print(f"  {len(cells):,} cells, {cells.niche.nunique():,} niches, "
          f"{cells.tissue.nunique()} tissues")

    dens = density_block(cells, a.min_cells)
    lymph_n = (cells[cells.category.isin(["B", "T", "plasma"])]
               .groupby("niche", observed=True).size().reindex(dens.index, fill_value=0))
    keep = dens.index[(dens.n_cells >= a.min_niche_cells) & (lymph_n >= a.min_lymphoid)]
    print(f"  {len(keep):,} of {len(dens):,} niches are aggregate-enriched "
          f"(>={a.min_niche_cells} cells and >={a.min_lymphoid} lymphoid)")
    if not len(keep):
        raise SystemExit("no niche qualifies — check the niche column and the thresholds")

    st = state_block(cells, a.min_cells).reindex(keep)
    dens = dens.reindex(keep)

    # Provenance per niche, so archetypes can be read against tissue and condition later.
    # `section` and `donor` are carried so a niche can be stratified by patient: the
    # reproducibility test needs it, and so does meeting decision B (every metric stratified
    # by section and by patient). Donor is the leading token of a section name.
    prov = (cells[cells.niche.isin(keep)]
            .groupby("niche", observed=True)
            .agg(tissue=("tissue", lambda s: s.value_counts().idxmax()),
                 tissue_purity=("tissue", lambda s: s.value_counts(normalize=True).max()),
                 section=("section", lambda s: s.value_counts().idxmax()),
                 section_purity=("section", lambda s: s.value_counts(normalize=True).max()),
                 n_sections=("section", "nunique"), n_cells=("cell_id", "size")))
    prov["donor"] = prov.section.astype(str).str.extract(r"^([A-Za-z]+[0-9]*)")[0]
    prov["scope"] = np.where(prov.tissue_purity >= 0.70, "tissue-private", "cross-tissue")

    # The audit trail: which donated label fed which category and state, over the cells
    # actually used. A feature matrix is unreadable a month later without it, and the map
    # itself will have moved on. Never derive this from CELLTYPE_MAP.tsv after the fact.
    used = cells[cells.niche.isin(keep)]
    labelmap = (used.groupby(["tissue", "source_label", "category", "resolution", "state"],
                             observed=True).size().rename("n_cells")
                .reset_index().sort_values(["tissue", "n_cells"], ascending=[True, False]))

    for name, df in [("state", st), ("density", dens), ("niches", prov),
                     ("labelmap", labelmap)]:
        p = tc.out_path(f"{a.out}_{name}.tsv")
        df.to_csv(p, sep="\t", index=(name != "labelmap"))
        print(f"  wrote {p}  {df.shape}")
    print(f"\n  state block: {st.shape[1]} features, "
          f"{st.isna().to_numpy().mean():.1%} NaN (unobserved category x niche)")


if __name__ == "__main__":
    main()
