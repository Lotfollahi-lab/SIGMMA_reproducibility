"""Cells inside the detector's regions, across tissues, in PCA space.

Step 1 of D28: stop asking whether the detector is right, and look at what is actually
inside the regions it proposes. Builds one cell-level object from every detected region in
the corpus, runs PCA, and plots PC1/PC2 coloured by expert cell type where an annotation
exists and grey where it does not.

The output h5ad is the working object for the rest of D28 (broad types -> states -> back to
tiles), so it is written even when the figure is all you wanted.

Three things this script has to get right, and each is a place to check the output:

GENE SPACE (D7). Panels differ: the Sanger Xenium 5K, the 253-470 gene sections, and
whatever the hest_* tissues carry. A PCA across tissues is only meaningful on genes they all
have, so the shared set is computed first and REPORTED. If it collapses to a handful of
genes, restrict --tissues rather than pretending the plot means something.

MEMBERSHIP. detections/*.parquet stores only a bounding box, not the blob (D27), so by
default a "cell inside a region" is a cell inside the box. For a region covering 42% of a
slide that is a loose definition. --exact re-derives true component membership by re-running
detect_tls_section.detect(), which costs a scoring pass per section and needs the SAME
parameters the detections were called with.

NORMALISATION. tls_common.read_spatial returns X already log1p (see RUNBOOK). It is not
logged again here. Check that before adding any further transform.

  python tls_cells_pca.py --scope cancer \
      --annot renal_cell_carcinoma=/nfs/team361/cl35/Mintflow/adata_st.h5ad:batch_renamed:level_3_cell_type:cell_id \
      --out results/tls_cells
"""
import argparse
from pathlib import Path

import anndata as ad
import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

import tls_common as tc
from q1_separability import corpus_cell_ids, h5_obs

NO_ANNOT = "no annotation"


def var_names(spatial_h5):
    with h5py.File(spatial_h5, "r") as h:
        return [g.decode() if isinstance(g, bytes) else str(g) for g in h["var/gene_name"][:]]


def parse_annot(spec):
    """tissue=path:section_col:label_col:cell_id_col"""
    tissue, rest = spec.split("=", 1)
    parts = rest.split(":")
    if len(parts) != 4:
        raise SystemExit(f"--annot needs path:section_col:label_col:cell_id_col, got {rest!r}")
    return tissue, dict(zip(["path", "section_col", "label_col", "cell_id_col"], parts))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--scope", default="cancer", choices=["cancer", "all"])
    p.add_argument("--tissues", help="comma-separated; overrides --scope")
    p.add_argument("--annot", action="append", default=[],
                   help="tissue=path:section_col:label_col:cell_id_col (repeatable)")
    p.add_argument("--exact", action="store_true",
                   help="re-derive true component membership instead of using the bbox")
    p.add_argument("--signature", default="lymphoid", choices=["lymphoid", "tls"])
    p.add_argument("--score", default="score_genes",
                   choices=["score_genes", "mean", "score_genes_prop"])
    p.add_argument("--grid-px", type=int, default=32)
    p.add_argument("--smooth", type=float, default=1.0)
    p.add_argument("--k", type=int, default=5)
    p.add_argument("--n-top", type=int, default=1)
    p.add_argument("--min-area-um2", type=float, default=10000.0)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--max-cells-per-section", type=int, default=40000)
    p.add_argument("--max-cells", type=int, default=300000,
                   help="global cap AFTER concatenation. sc.pp.scale densifies the "
                        "matrix and PCA then copies it, so peak memory is roughly "
                        "2 x cells x genes x 4 bytes. 800k cells x 3.3k genes needs "
                        "~21 GB and gets killed; 300k needs ~8 GB. 0 disables the cap.")
    p.add_argument("--min-panel", type=int, default=1000,
                   help="drop sections whose panel is smaller than this. The corpus mixes "
                        "a ~5K panel with 253-470 gene sections; keeping both leaves ~14 "
                        "shared genes, so the small ones must go or the analysis cannot "
                        "happen. 0 keeps everything.")
    p.add_argument("--min-shared-genes", type=int, default=100)
    p.add_argument("--n-pcs", type=int, default=50)
    p.add_argument("--umap", action="store_true",
                   help="also compute a UMAP from the PCs and plot it beside "
                        "PC1/PC2. t-SNE is deliberately not offered: UMAP "
                        "answers the same question and scales better.")
    p.add_argument("--plot-cells", type=int, default=250000)
    p.add_argument("--out", default="results/tls_cells")
    args = p.parse_args()

    rng = np.random.default_rng(args.seed)
    annots = dict(parse_annot(a) for a in args.annot)
    corpus = tc.load_corpus()

    tissues = ([t.strip() for t in args.tissues.split(",")] if args.tissues
               else tc.cancer_tissues if args.scope == "cancer"
               else sorted(corpus["tissue"].unique()))
    print(f"tissues: {', '.join(tissues)}")

    # ---- which sections have detections and a readable spatial file
    todo = []
    for r in corpus.itertuples():
        if r.tissue not in tissues or not isinstance(getattr(r, "spatial_h5", None), str):
            continue
        pq = tc.resolve("detections", f"{r.sample_name}.parquet")
        if pq.exists():
            todo.append((r, pq))
    print(f"{len(todo)} sections with detections")
    if not todo:
        raise SystemExit("nothing to do")

    # ---- pass 1: the shared gene space (D7). Cheap: var only, no X.
    panels = {r.sample_name: (r.tissue, var_names(r.spatial_h5)) for r, _ in todo}
    sizes = pd.DataFrame([{"section": s, "tissue": t, "n_genes": len(g)}
                          for s, (t, g) in panels.items()])
    print("\npanel size per tissue (min / median / max, n sections):")
    print(sizes.groupby("tissue").n_genes.agg(["min", "median", "max", "size"]).to_string())

    # The corpus mixes a ~5K panel with 253-470 gene sections. Keeping both collapses the
    # shared space to ~14 genes, so a cross-tissue analysis is impossible until the small
    # ones are dropped. Dropping is reported per tissue, never silent.
    small = sizes[sizes.n_genes < args.min_panel]
    if len(small):
        print(f"\ndropping {len(small)} sections with a panel below {args.min_panel:,} genes:")
        print(small.groupby("tissue").agg(sections=("section", "size"),
                                          max_genes=("n_genes", "max")).to_string())
        drop = set(small.section)
        todo = [(r, pq) for r, pq in todo if r.sample_name not in drop]
        panels = {k: v for k, v in panels.items() if k not in drop}
        if not todo:
            raise SystemExit("every section was dropped -- lower --min-panel")
        gone = set(small.tissue) - {t for t, _ in panels.values()}
        if gone:
            print(f"TISSUES LOST ENTIRELY: {', '.join(sorted(gone))}")

    shared = sorted(set.intersection(*[set(g) for _, g in panels.values()]))
    print(f"\n{len(todo)} sections kept, {len(shared):,} genes shared across all of them")
    if len(shared) < args.min_shared_genes:
        raise SystemExit(
            f"only {len(shared)} genes are shared -- a cross-tissue PCA on that is not "
            f"meaningful. Raise --min-panel (the small-panel sections are the usual cause), "
            f"restrict --tissues, or lower --min-shared-genes deliberately.")

    # ---- pass 2: cells inside regions
    Xs, obs_rows = [], []
    for r, pq in todo:
        det = pd.read_parquet(pq)
        if len(det) == 0 or "x0" not in det.columns:
            continue
        xy, names, X = tc.read_spatial(r.spatial_h5)     # X is ALREADY log1p
        cids = corpus_cell_ids(r.spatial_h5)
        col = {g: i for i, g in enumerate(names)}
        keep_cols = np.array([col[g] for g in shared])

        if args.exact:
            from detect_tls_section import detect, mpp, signature_score
            genes = [g for g in tc.load_tls_signature(args.signature) if g in col]
            score = signature_score(X, names, genes, args.score, args.seed)
            min_cells = max(1, int(round(args.min_area_um2 / (args.grid_px * mpp) ** 2)))
            _, cell_comp, _ = detect(xy, score, args.grid_px, args.smooth, args.k,
                                     args.n_top, min_cells)
            member = cell_comp > 0
            owner = np.where(member, [f"{r.sample_name}:{c}" for c in cell_comp], None)
        else:
            member = np.zeros(len(xy), bool)
            owner = np.array([None] * len(xy), dtype=object)
            for d in det.itertuples():
                m = ((xy[:, 0] >= d.x0) & (xy[:, 0] < d.x1) &
                     (xy[:, 1] >= d.y0) & (xy[:, 1] < d.y1))
                owner[m & ~member] = d.tls_id
                member |= m

        idx = np.where(member)[0]
        if idx.size == 0:
            continue
        if idx.size > args.max_cells_per_section:
            idx = np.sort(rng.choice(idx, args.max_cells_per_section, replace=False))

        Xs.append(X[idx][:, keep_cols])
        obs_rows.append(pd.DataFrame({
            "cell_id": np.asarray(cids)[idx],
            "section": r.sample_name, "tissue": r.tissue,
            "tls_id": owner[idx],
            "x": xy[idx, 0], "y": xy[idx, 1],
        }))
        print(f"  {r.sample_name:28s} {len(det):3d} regions  {idx.size:7,d} cells", flush=True)

    if not Xs:
        raise SystemExit("no cells found inside any region")

    A = ad.AnnData(sp.vstack(Xs).tocsr(), obs=pd.concat(obs_rows, ignore_index=True))
    A.var_names = shared
    A.obs_names = (A.obs.section.astype(str) + ":" + A.obs.cell_id.astype(str)).values
    A.obs_names_make_unique()
    print(f"\n{A.n_obs:,} cells x {A.n_vars:,} genes, {A.obs.section.nunique()} sections, "
          f"{A.obs.tissue.nunique()} tissues")

    # ---- attach expert cell types where we have them
    A.obs["cell_type"] = NO_ANNOT
    for tissue, cfg in annots.items():
        d_sec = h5_obs(cfg["path"], cfg["section_col"])
        d_lab = h5_obs(cfg["path"], cfg["label_col"])
        d_cid = h5_obs(cfg["path"], cfg["cell_id_col"])
        if d_sec is None or d_lab is None or d_cid is None:
            print(f"  !! {tissue}: missing one of the annot columns -- skipped")
            continue
        n = 0
        for sec in A.obs.loc[A.obs.tissue == tissue, "section"].unique():
            m = d_sec == sec
            if not m.sum():
                continue
            lab = pd.Series(d_lab[m], index=d_cid[m])
            lab = lab[~lab.index.duplicated()]
            rows = (A.obs.section == sec).values
            mapped = lab.reindex(A.obs.cell_id[rows]).values
            got = pd.notna(mapped)
            A.obs.loc[rows, "cell_type"] = np.where(got, mapped, NO_ANNOT)
            n += int(got.sum())
        print(f"  {tissue}: {n:,} cells carry an expert label")
    A.obs["annotated"] = A.obs.cell_type != NO_ANNOT
    print(f"\nannotated overall: {A.obs.annotated.sum():,} of {A.n_obs:,} "
          f"({100 * A.obs.annotated.mean():.1f}%)")
    print(A.obs.groupby("tissue", observed=True).annotated.mean().mul(100).round(1)
          .to_string())

    # ---- global cap before scaling. This is the step that killed earlier runs: scale()
    # densifies and pca() then copies, so peak memory is ~2 x cells x genes x 4 bytes.
    if args.max_cells and A.n_obs > args.max_cells:
        keep = np.sort(rng.choice(A.n_obs, args.max_cells, replace=False))
        A = A[keep].copy()
        print(f"subsampled to {A.n_obs:,} cells for the PCA (--max-cells)")
    gb = 2 * A.n_obs * A.n_vars * 4 / 1e9
    print(f"dense peak for scale+PCA: ~{gb:.1f} GB. Request at least {int(gb * 1.6) + 4} GB.")

    # ---- PCA. X is already log1p; scale then PCA, no second log.
    sc.pp.scale(A, max_value=10)
    sc.tl.pca(A, n_comps=min(args.n_pcs, A.n_vars - 1, A.n_obs - 1), random_state=args.seed)
    vr = A.uns["pca"]["variance_ratio"]
    print(f"\nPC1 {100*vr[0]:.1f}% of variance, PC2 {100*vr[1]:.1f}%, "
          f"first {len(vr)} PCs {100*vr.sum():.1f}%")

    if args.umap:
        sc.pp.neighbors(A, n_neighbors=15, n_pcs=A.obsm["X_pca"].shape[1],
                        random_state=args.seed)
        sc.tl.umap(A, random_state=args.seed)
        print("UMAP done")

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    A.write_h5ad(out.with_suffix(".h5ad"))
    print(f"wrote {out.with_suffix('.h5ad')}")

    # ---- plot: grey underneath, annotated on top
    P = A.obsm["X_pca"]
    idx = np.arange(A.n_obs)
    if A.n_obs > args.plot_cells:
        idx = np.sort(rng.choice(idx, args.plot_cells, replace=False))
        print(f"plotting {len(idx):,} of {A.n_obs:,} cells")
    o = A.obs.iloc[idx]
    p1, p2 = P[idx, 0], P[idx, 1]

    embs = [("PCA", P[idx, 0], P[idx, 1], f"PC1 ({100*vr[0]:.1f}%)", f"PC2 ({100*vr[1]:.1f}%)")]
    if "X_umap" in A.obsm:
        U = A.obsm["X_umap"]
        embs.append(("UMAP", U[idx, 0], U[idx, 1], "UMAP1", "UMAP2"))

    fig, axes = plt.subplots(len(embs), 2, figsize=(17, 7.4 * len(embs)), squeeze=False)

    grey = (o.cell_type == NO_ANNOT).values
    cmap = plt.get_cmap("tab20")
    types = o.cell_type[~grey].value_counts()
    for row, (nm, a1, a2, xl, yl) in enumerate(embs):
        ax = axes[row][0]
        ax.scatter(a1[grey], a2[grey], s=1.2, c="#D8D3D6", linewidths=0,
                   label=f"{NO_ANNOT} ({grey.sum():,})", rasterized=True)
        for i, (t, n) in enumerate(types.items()):
            m = (o.cell_type == t).values
            ax.scatter(a1[m], a2[m], s=2.2, c=[cmap(i % 20)], linewidths=0,
                       label=f"{t} ({n:,})", rasterized=True)
        if row == 0:
            ax.legend(frameon=False, fontsize=6, markerscale=4, loc="best", ncol=2)
        ax.set_title(f"{nm} — expert cell type (grey = no annotation)", fontsize=10)

        ax = axes[row][1]
        for i, (t, g) in enumerate(o.groupby("tissue", observed=True)):
            m = (o.tissue == t).values
            ax.scatter(a1[m], a2[m], s=1.6, c=[cmap(i % 20)], linewidths=0,
                       label=f"{t} ({m.sum():,})", rasterized=True)
        if row == 0:
            ax.legend(frameon=False, fontsize=7, markerscale=5, loc="best")
        ax.set_title(f"{nm} — tissue", fontsize=10)

        for ax in axes[row]:
            ax.set_xlabel(xl); ax.set_ylabel(yl)
            ax.set_xticks([]); ax.set_yticks([])

    fig.suptitle(f"Cells inside detected regions  ·  {A.n_obs:,} cells  ·  "
                 f"{A.n_vars:,} shared genes  ·  "
                 f"{'exact membership' if args.exact else 'bounding-box membership'}",
                 fontsize=12)
    fig.text(0.5, 0.005,
             "If the two columns show the same structure, the embedding is separating TISSUE, "
             "not cell type, and broad-type clustering should be done per tissue or on "
             "integrated data.",
             ha="center", fontsize=8.5, style="italic", color="#6E6478")
    fig.tight_layout(rect=[0, 0.03, 1, 0.96])
    for ext in (".png", ".svg"):
        fig.savefig(out.with_name(out.name + "_pca").with_suffix(ext),
                    dpi=150, bbox_inches="tight")
    print(f"wrote {out.with_name(out.name + '_pca')}.png / .svg")


if __name__ == "__main__":
    main()
