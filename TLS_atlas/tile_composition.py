"""Per-tile cell composition from markers, with no clustering, and the check that it works.

Mo's proposal (2026-08-25): partition the tissue into tiles, then use the percentage of each
cell type plus the organisation markers to call tiles and patches containing aggregates.

Why no clustering is needed HERE. Per-cell calls at Xenium depth are noisy -- a real T cell
can carry zero CD3D counts. That noise is the usual reason to cluster. But the unit
downstream is the 128 um TILE, which holds 50-200 cells, so per-cell errors average out. We
need the FRACTION to be right, not every cell. `--validate` measures exactly that against the
expert annotation, per tile, and if the correlation is high the clustering step is not needed
for this purpose at all.

Two kinds of marker, kept apart on purpose:

  IDENTITY   are lymphocytes here            B / T / plasma, plus a real "other" set
  ORGANISATION  are they organised into a follicle
             CR2, FCER2 (FDC), CXCL13, CXCR5 (B-zone chemokine pair), PDCD1 (Tfh)

Composition alone cannot separate a diffuse T infiltrate from a follicle -- skin has 40,000
T cells and 80 B cells (2026-08-25). The organisation markers are what make the call
specific, which is why they are scored separately and never folded into the fractions.

The "other" set is not a dustbin. Inside ccRCC's detected regions only 45% of annotated cells
are lymphoid; the rest are macrophages, tumour epithelium, DCs, fibroblasts and vasculature.

  python tile_composition.py --scope cancer --out results/tiles_comp
  python tile_composition.py --tissues renal_cell_carcinoma --validate \
      --donated /nfs/team361/cl35/Mintflow/adata_st.h5ad --out results/tiles_comp_rcc
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import ndimage

import tls_common as tc
from q1_separability import corpus_cell_ids, h5_obs, lymphoid_pat

# --- identity: what the cell IS. Assigned per cell by highest score above a floor.
IDENTITY = {
    "B":        ["MS4A1", "CD79A", "CD79B", "CD19", "BANK1"],
    "T":        ["CD3D", "CD3E", "CD2", "TRBC2", "IL7R"],
    "plasma":   ["MZB1", "XBP1", "SDC1", "DERL3"],
    "myeloid":  ["CD68", "CD14", "LYZ", "C1QA", "C1QB", "CSF1R"],
    "DC":       ["CLEC9A", "CD1C", "LAMP3"],
    "endothelial": ["PECAM1", "VWF", "CDH5", "CLDN5"],
    "fibroblast":  ["COL1A1", "COL1A2", "DCN", "LUM"],
    "muscle":   ["ACTA2", "MYH11", "TAGLN", "RGS5"],
    "epithelial": ["EPCAM", "KRT8", "KRT18", "KRT19"],
}
LYMPHOID = ["B", "T", "plasma"]

# --- organisation: is the lymphocyte collection STRUCTURED. Never mixed into the fractions.
ORGANISATION = {
    "FDC":      ["CR2", "FCER2"],          # follicular dendritic cells, Fridman's grading pair
    "B_zone":   ["CXCL13", "CXCR5"],       # B-zone chemokine and its receptor
    "Tfh":      ["PDCD1"],
    "T_zone":   ["CCL19", "CXCL12"],       # CCL21 is NOT on the panel
    "GC":       ["AICDA", "BCL6", "MKI67"],
}


def cell_scores(X, names, sets):
    """Mean log1p expression over each marker set, per cell. Plain mean, not score_genes:
    on a targeted panel the control set is other cell-type markers, so background
    subtraction removes real signal (D19, measured 0.771 vs 0.565 AUROC)."""
    col = {g: i for i, g in enumerate(names)}
    out, used = {}, {}
    for k, genes in sets.items():
        have = [g for g in genes if g in col]
        used[k] = have
        out[k] = (np.asarray(X[:, [col[g] for g in have]].mean(axis=1)).ravel()
                  if have else np.zeros(X.shape[0], np.float32))
    return pd.DataFrame(out), used


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--scope", default="cancer", choices=["cancer", "all"])
    p.add_argument("--tissues")
    p.add_argument("--floor", type=float, default=0.05,
                   help="a cell must score at least this on its best identity set, else it "
                        "is 'unassigned' rather than forced into the nearest type")
    p.add_argument("--lymphoid-frac", type=float, default=0.5)
    p.add_argument("--min-b", type=int, default=5,
                   help="absolute B-cell floor per tile. A follicle needs a B compartment; "
                        "without this a pure T infiltrate passes the fraction test")
    p.add_argument("--min-cells", type=int, default=10)
    p.add_argument("--validate", action="store_true")
    p.add_argument("--donated")
    p.add_argument("--section-col", default="batch_renamed")
    p.add_argument("--label-col", default="level_3_cell_type")
    p.add_argument("--cell-id-col", default="cell_id")
    p.add_argument("--out", default="results/tiles_comp")
    args = p.parse_args()
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)

    corpus = tc.load_corpus()
    tissues = ([t.strip() for t in args.tissues.split(",")] if args.tissues
               else tc.cancer_tissues if args.scope == "cancer"
               else sorted(corpus.tissue.unique()))

    d_sec = d_lab = d_cid = None
    if args.validate:
        if not args.donated:
            raise SystemExit("--validate needs --donated")
        d_sec = h5_obs(args.donated, args.section_col)
        d_lab = h5_obs(args.donated, args.label_col)
        d_cid = h5_obs(args.donated, args.cell_id_col)
        lymph_labels = sorted({l for l in set(d_lab) if lymphoid_pat.search(l)})
        print(f"expert lymphoid labels: {', '.join(lymph_labels)}")

    all_tiles, reported = [], False
    for r in corpus.itertuples():
        if r.tissue not in tissues or not isinstance(getattr(r, "spatial_h5", None), str):
            continue
        xy, names, X = tc.read_spatial(r.spatial_h5)
        ident, used_i = cell_scores(X, names, IDENTITY)
        organ, used_o = cell_scores(X, names, ORGANISATION)
        if not reported:
            for k, g in {**used_i, **used_o}.items():
                miss = [x for x in {**IDENTITY, **ORGANISATION}[k] if x not in g]
                print(f"  {k:12s} {len(g)} genes" + (f"   MISSING {', '.join(miss)}" if miss else ""))
            reported = True

        best = ident.idxmax(axis=1)
        best[ident.max(axis=1) < args.floor] = "unassigned"
        df = pd.DataFrame({"tx": (xy[:, 0] // tc.fov).astype(int) * tc.fov,
                           "ty": (xy[:, 1] // tc.fov).astype(int) * tc.fov,
                           "call": best.values})
        for k in organ:
            df[f"org_{k}"] = organ[k].values

        if args.validate and d_sec is not None:
            m = d_sec == r.sample_name
            lab = pd.Series(d_lab[m], index=d_cid[m])
            lab = lab[~lab.index.duplicated()].reindex(corpus_cell_ids(r.spatial_h5))
            df["expert"] = lab.values
            df["expert_lymph"] = df["expert"].isin(lymph_labels)

        g = df.groupby(["tx", "ty"])
        t = pd.DataFrame({"n_cells": g.size()})
        for k in IDENTITY:
            t[f"frac_{k}"] = g["call"].apply(lambda s, k=k: (s == k).mean())
            t[f"n_{k}"] = g["call"].apply(lambda s, k=k: int((s == k).sum()))
        for k in organ:
            t[f"org_{k}"] = g[f"org_{k}"].mean()
        if "expert" in df:
            t["n_expert"] = g["expert"].apply(lambda s: s.notna().sum())
            t["expert_lymph_frac"] = g["expert_lymph"].mean()
        t = t[t.n_cells >= args.min_cells].reset_index()
        t["frac_lymphoid"] = t[[f"frac_{k}" for k in LYMPHOID]].sum(axis=1)
        # identity says lymphocytes are here; organisation says they are structured.
        t["is_aggregate"] = ((t.frac_lymphoid >= args.lymphoid_frac) & (t.n_B >= args.min_b))
        t["section"], t["tissue"] = r.sample_name, r.tissue

        # patches: 8-connected runs of aggregate tiles on the 128 um grid
        if t.is_aggregate.any():
            gx = (t.tx // tc.fov).astype(int); gy = (t.ty // tc.fov).astype(int)
            img = np.zeros((gy.max() + 2, gx.max() + 2), bool)
            sel = t.is_aggregate.values
            img[gy[sel], gx[sel]] = True
            lab_img, _ = ndimage.label(img, structure=np.ones((3, 3), int))
            t["patch"] = [f"{r.sample_name}:{lab_img[y, x]}" if lab_img[y, x] else None
                          for x, y in zip(gx, gy)]
        else:
            t["patch"] = None
        all_tiles.append(t)
        print(f"  {r.sample_name:28s} {len(t):5,d} tiles  "
              f"{int(t.is_aggregate.sum()):4d} aggregate  "
              f"{t.patch.nunique():3d} patches", flush=True)

    if not all_tiles:
        raise SystemExit("no sections processed")
    T = pd.concat(all_tiles, ignore_index=True)
    T.to_parquet(out.with_suffix(".parquet"), index=False)
    print(f"\n{len(T):,} tiles, {int(T.is_aggregate.sum()):,} aggregate "
          f"({100*T.is_aggregate.mean():.1f}%), {T.patch.nunique():,} patches")
    print(T.groupby("tissue", observed=True)
          .agg(tiles=("n_cells", "size"), aggregate=("is_aggregate", "sum"),
               pct=("is_aggregate", lambda s: round(100 * s.mean(), 1))).to_string())
    print(f"wrote {out.with_suffix('.parquet')}")

    if "expert_lymph_frac" not in T.columns:
        return

    # ---- the check: does the marker fraction reproduce the expert fraction, per tile?
    v = T[T.n_expert >= 20]
    rho = v.frac_lymphoid.corr(v.expert_lymph_frac, method="spearman")
    pear = v.frac_lymphoid.corr(v.expert_lymph_frac)
    agree = ((v.frac_lymphoid >= args.lymphoid_frac) ==
             (v.expert_lymph_frac >= args.lymphoid_frac)).mean()
    print(f"\nVALIDATION on {len(v):,} tiles with >=20 expert-labelled cells")
    print(f"  spearman {rho:.3f}   pearson {pear:.3f}   "
          f"same call at {args.lymphoid_frac:.2f}: {100*agree:.1f}%")
    print("  If spearman is high, per-cell noise averages out at tile level and the")
    print("  clustering route is not needed for composition. If it is low, it is needed.")

    fig, ax = plt.subplots(figsize=(6, 6))
    ax.scatter(v.expert_lymph_frac, v.frac_lymphoid, s=4, alpha=.25, linewidths=0,
               c="#6D2E46", rasterized=True)
    ax.plot([0, 1], [0, 1], "k--", lw=1)
    ax.axhline(args.lymphoid_frac, color="#3B8EA5", lw=.8)
    ax.axvline(args.lymphoid_frac, color="#3B8EA5", lw=.8)
    ax.set_xlabel("expert lymphoid fraction"); ax.set_ylabel("marker lymphoid fraction")
    ax.set_title(f"per-tile agreement  ·  spearman {rho:.3f}  ·  {len(v):,} tiles",
                 fontsize=10)
    fig.tight_layout()
    for ext in (".png", ".pdf"):
        fig.savefig(out.with_name(out.name + "_validation").with_suffix(ext),
                    dpi=200, bbox_inches="tight")
    print(f"wrote {out.name}_validation.png")


if __name__ == "__main__":
    main()
