"""Broad cell types, one tissue at a time. Machine proposes clusters, you name them.

D28 step 1. Clustering is done PER TISSUE on purpose: in the joint space the biggest
differences are between organs, so joint clusters come out as "kidney cells" vs "CTCL cells"
rather than "T cells" vs "B cells". Sections within a tissue ARE batches and are corrected;
tissue is never corrected, because that is the variable the project is about (D15).

Two modes, and the manual step sits between them.

  propose:  cluster, plot, score markers, and write a cluster -> name TEMPLATE you fill in
  apply:    read the filled template back and write the labels into the h5ad

  python annotate_broad.py propose --tissue renal_cell_carcinoma \
      --h5ad results/tls_cells.h5ad --out results/broad_rcc
  # edit results/broad_rcc_names.tsv, then
  python annotate_broad.py apply --tissue renal_cell_carcinoma \
      --h5ad results/tls_cells.h5ad --names results/broad_rcc_names.tsv \
      --out results/broad_rcc

Where a tissue already has expert labels (ccRCC), `propose` prints a cluster x expert-label
crosstab so you can check your naming against theirs instead of guessing. Do that tissue
first: it is the only way to know the recipe works before applying it where nothing can be
checked.
"""
import argparse
from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

# Broad types only. States (CD4 vs CD8 vs Treg) are step 2, inside each type.
#
# PROVENANCE, stated plainly. These are canonical markers, curated here, consistent with the
# immune taxonomy of Dominguez Conde et al., Science 2022 (CellTypist; 16 tissues, ~360k
# cells, 45 immune types). They are NOT transcribed from that paper's supplementary tables.
# To actually use CellTypist, run the package with its pretrained model -- a separate and
# better step than a hand-curated list. Workflow follows Heumos et al., Nat Rev Genet 2023.
#
# Panel gaps that matter here: no PTPRC, no JCHAIN, no immunoglobulin genes at all.
MARKERS = {
    "T cell":        ["CD3D", "CD3E", "CD2", "TRBC2", "IL7R", "CD8A", "CD4"],
    "B cell":        ["MS4A1", "CD79A", "CD79B", "CD19", "BANK1", "CR2"],
    "Plasma cell":   ["MZB1", "XBP1", "SDC1", "DERL3"],
    "NK":            ["NKG7", "GNLY", "KLRD1", "KLRF1"],
    "Myeloid":       ["CD68", "CD14", "LYZ", "C1QA", "C1QB", "ITGAX", "CSF1R"],
    "DC":            ["CLEC9A", "CD1C", "LAMP3", "CCR7"],
    "Mast":          ["TPSAB1", "CPA3", "KIT"],
    "Endothelial":   ["PECAM1", "VWF", "CDH5", "CLDN5"],
    "Fibroblast":    ["COL1A1", "COL1A2", "DCN", "LUM", "PDGFRB"],
    "Smooth muscle": ["ACTA2", "MYH11", "RGS5", "TAGLN"],
    "Epithelial":    ["EPCAM", "KRT8", "KRT18", "KRT19", "CDH1"],
    "Proliferating": ["MKI67", "TOP2A", "PCNA"],
}


def load(h5ad, tissue):
    A = ad.read_h5ad(h5ad)
    A = A[A.obs.tissue == tissue].copy()
    if A.n_obs == 0:
        raise SystemExit(f"no cells for tissue {tissue!r} in {h5ad}")
    print(f"{A.n_obs:,} cells x {A.n_vars:,} genes, "
          f"{A.obs.section.nunique()} sections")
    return A


def embed(A, harmony, res, seed, n_pcs):
    # X in tls_cells.h5ad has already been scaled; scaling twice would be wrong.
    sc.tl.pca(A, n_comps=min(n_pcs, A.n_vars - 1, A.n_obs - 1), random_state=seed)
    rep = "X_pca"
    if harmony and A.obs.section.nunique() > 1:
        # sections within a tissue are batches. tissue itself is NEVER corrected (D15).
        # harmonypy is called directly: scanpy's harmony_integrate wrapper writes the
        # result back with the wrong orientation against the installed harmonypy, and
        # fails with "Value had shape (30,)" (measured 2026-08-26). The correction itself
        # is fine, only the hand-off is broken.
        import harmonypy
        ho = harmonypy.run_harmony(A.obsm["X_pca"], A.obs, ["section"])
        Z = np.asarray(ho.Z_corr)
        if Z.shape[0] != A.n_obs:
            Z = Z.T
        if Z.shape[0] != A.n_obs:
            raise SystemExit(f"harmony returned {Z.shape}, expected {A.n_obs} rows")
        A.obsm["X_pca_harmony"] = np.ascontiguousarray(Z, dtype=np.float32)
        rep = "X_pca_harmony"
        print(f"harmony over section (within tissue only): {Z.shape}")
    sc.pp.neighbors(A, use_rep=rep, n_neighbors=15, random_state=seed)
    sc.tl.leiden(A, resolution=res, key_added="cluster", random_state=seed)
    sc.tl.umap(A, random_state=seed)
    print(f"{A.obs.cluster.nunique()} clusters at resolution {res}")
    return A


def score_markers(A):
    """Plain mean over each set's genes, per cell. NOT sc.tl.score_genes.

    score_genes subtracts a control set sampled from the same abundance bins. That is wrong
    twice over here. First, on a targeted panel the control is other cell-type markers, so
    the subtraction removes real signal -- measured on this corpus at 0.771 AUROC for plain
    mean against 0.565 for score_genes (D19). Second, X in tls_cells.h5ad is already z-scored
    per gene, so the background it tries to remove is gone already.

    Sets with no genes on the panel are kept as NaN and announced, never dropped: a set that
    silently disappears takes its cells with it, and they are absorbed into whichever other
    set happens to score highest. NK cells landing in the T-cell clusters is exactly that.
    """
    present = {}
    for name, genes in MARKERS.items():
        have = [g for g in genes if g in A.var_names]
        present[name] = have
        miss = [g for g in genes if g not in A.var_names]
        if have:
            A.obs[f"score_{name}"] = np.asarray(A[:, have].X.mean(axis=1)).ravel()
            if miss:
                print(f"  {name:14s} {len(have)}/{len(genes)} genes"
                      f"   missing: {', '.join(miss)}")
        else:
            A.obs[f"score_{name}"] = np.nan
            print(f"  !! {name}: NO genes of this set are on the panel. Cells of this type "
                  f"will be absorbed into whichever set scores highest. Missing: "
                  f"{', '.join(miss)}")
    return present


def main():
    p = argparse.ArgumentParser()
    p.add_argument("mode", choices=["propose", "apply"])
    p.add_argument("--h5ad", required=True)
    p.add_argument("--tissue", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--names", help="filled template, for apply")
    p.add_argument("--resolution", type=float, default=0.5,
                   help="leiden resolution. Broad types want it LOW; 0.5 is a start. "
                        "Too high and you split T cells into six clusters you then have to "
                        "merge by hand.")
    p.add_argument("--n-pcs", type=int, default=30)
    p.add_argument("--no-harmony", action="store_true")
    p.add_argument("--seed", type=int, default=0)
    args = p.parse_args()
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)

    A = load(args.h5ad, args.tissue)

    if args.mode == "apply":
        names = pd.read_csv(args.names, sep="\t", dtype=str).set_index("cluster")["name"]
        blank = names[names.isna() | (names.str.strip() == "")]
        if len(blank):
            raise SystemExit(f"{len(blank)} clusters still unnamed in {args.names}: "
                             f"{', '.join(blank.index)}")
        clus = pd.read_csv(out.with_name(out.name + "_clusters.tsv"), sep="\t",
                           dtype=str).set_index("cell")["cluster"]
        tab = pd.read_csv(out.with_name(out.name + "_clusters.tsv"), sep="\t",
                          dtype={"cell": str, "cluster": str}).set_index("cell")
        A.obs["cluster"] = tab["cluster"].reindex(A.obs_names).values
        A.obs["broad_type"] = A.obs["cluster"].map(names).values
        n = A.obs.broad_type.notna().sum()
        print(f"labelled {n:,} of {A.n_obs:,} cells\n")
        print(A.obs.broad_type.value_counts().to_string())
        lym = ["B cell", "Plasma cell", "T cell", "T cell proliferating"]
        got = A.obs.broad_type.isin(lym)
        print(f"\nlymphoid: {got.sum():,} cells, {100*got.mean():.1f}% of the tissue")
        A.write_h5ad(out.with_name(out.name + "_labelled.h5ad"))
        print(f"wrote {out.name}_labelled.h5ad")

        # the plots coloured by OUR names, which nothing produced until now
        cmapl = [c for nm in ("tab20", "tab20b", "tab20c")
                 for c in [plt.get_cmap(nm)(i) for i in range(20)]]
        order = A.obs.broad_type.value_counts()
        order = order[order > 0]

        def draw(xs, ys, fname, title, invert=False, mask=None):
            fig, ax = plt.subplots(figsize=(8.5, 8.5))
            for c, (t, cnt) in zip(cmapl, order.items()):
                k = (A.obs.broad_type == t).values
                if mask is not None:
                    k &= mask
                if k.sum():
                    ax.scatter(xs[k], ys[k], s=3, c=[c], alpha=.45, linewidths=0,
                               rasterized=True, label=f"{t} ({k.sum():,})")
            leg = ax.legend(frameon=False, fontsize=8, markerscale=4, loc="center left",
                            bbox_to_anchor=(1.01, 0.5))
            for h in leg.legend_handles:
                h.set_alpha(1.0)
            if invert:
                ax.invert_yaxis(); ax.set_aspect("equal")
            ax.set_xticks([]); ax.set_yticks([]); ax.set_title(title, fontsize=11)
            fig.savefig(out.with_name(out.name + fname), dpi=200, bbox_inches="tight")
            plt.close(fig)
            print(f"wrote {out.name}{fname}")

        u1 = tab["umap1"].reindex(A.obs_names).to_numpy()
        u2 = tab["umap2"].reindex(A.obs_names).to_numpy()
        draw(u1, u2, "_labelled_umap.png", f"{args.tissue} — our broad types")
        if {"x", "y"}.issubset(A.obs.columns):
            sec = A.obs.section.value_counts().index[0]
            m = (A.obs.section == sec).values
            draw(A.obs.x.to_numpy(), A.obs.y.to_numpy(), "_labelled_spatial.png",
                 f"{sec} — our broad types, in real space", invert=True, mask=m)
        return

    A = embed(A, not args.no_harmony, args.resolution, args.seed, args.n_pcs)
    present = score_markers(A)

    # cluster x marker-score table: this is what you read to name the clusters
    cols = [f"score_{k}" for k in MARKERS]      # ALL sets, empty ones included as NaN
    mean = A.obs.groupby("cluster", observed=True)[cols].mean()
    mean.columns = [c.replace("score_", "") for c in mean.columns]
    size = A.obs.cluster.value_counts().rename("cells")
    tbl = mean.join(size)
    tbl["best_marker_set"] = mean.idxmax(axis=1)
    dead = [k for k, v in present.items() if not v]
    if dead:
        print(f"\nSETS WITH NO GENES ON THIS PANEL: {', '.join(dead)} -- shown as NaN above. "
              f"Those cell types cannot be called, and their cells are somewhere in the other "
              f"clusters.")
    tbl.to_csv(out.with_name(out.name + "_marker_scores.tsv"), sep="\t")
    print("\ncluster x marker score (higher = more like that type):")
    print(tbl.round(2).to_string())

    # the template you fill in. best_marker_set is a SUGGESTION, not an answer.
    tmpl = pd.DataFrame({"cluster": tbl.index, "cells": tbl["cells"].values,
                         "suggested": tbl["best_marker_set"].values, "name": ""})
    tmpl.to_csv(out.with_name(out.name + "_names.tsv"), sep="\t", index=False)
    keep = A.obs[["cluster", "section"]].copy()
    keep["umap1"], keep["umap2"] = A.obsm["X_umap"][:, 0], A.obsm["X_umap"][:, 1]
    for c in ("x", "y"):
        if c in A.obs:
            keep[c] = A.obs[c].values
    keep.rename_axis("cell").to_csv(out.with_name(out.name + "_clusters.tsv"), sep="\t")

    # against expert labels where they exist -- the only real check
    if (A.obs.cell_type != "not annotated (no reference for this tissue)").any():
        ct = pd.crosstab(A.obs.cluster, A.obs.cell_type)
        ct = ct.loc[:, ct.sum() > 0]
        ct.to_csv(out.with_name(out.name + "_vs_expert.tsv"), sep="\t")
        frac = ct.div(ct.sum(1), axis=0)
        print("\ncluster vs EXPERT label (top match per cluster):")
        print(pd.DataFrame({"top_expert": frac.idxmax(1),
                            "fraction": frac.max(1).round(2),
                            "cells": ct.sum(1)}).to_string())

    # ---- how far does the expert check actually reach?
    # The annotation covers only some SECTIONS, so the cells it can check are not a random
    # sample. A cluster whose cells sit mostly in unannotated sections was never validated,
    # however convincing its marker score looks.
    if (A.obs.cell_type != NO_ANNOT).any():
        by_sec = A.obs.groupby("section", observed=True)["cell_type"].apply(
            lambda v: (v != NO_ANNOT).any())
        A.obs["in_annot_section"] = A.obs.section.map(by_sec).values
        reach = A.obs.groupby("cluster", observed=True).agg(
            cells=("cluster", "size"),
            pct_in_annot_sections=("in_annot_section", lambda v: round(100 * v.mean(), 1)),
            pct_cells_labelled=("cell_type", lambda v: round(100 * (v != NO_ANNOT).mean(), 1)))
        a = A.obs[A.obs.in_annot_section].cluster.value_counts(normalize=True).mul(100)
        u = A.obs[~A.obs.in_annot_section].cluster.value_counts(normalize=True).mul(100)
        reach["share_annot_sections"] = a.reindex(reach.index).round(1)
        reach["share_unannot_sections"] = u.reindex(reach.index).round(1)
        reach["drift"] = (reach.share_unannot_sections - reach.share_annot_sections).round(1)
        reach.to_csv(out.with_name(out.name + "_validation_reach.tsv"), sep="\t")
        print(f"\nEXPERT CHECK REACHES {int(by_sec.sum())} of {A.obs.section.nunique()} "
              f"sections, {100*(A.obs.cell_type != NO_ANNOT).mean():.1f}% of cells")
        print(reach.to_string())
        thin = reach[reach.pct_cells_labelled < 15]
        if len(thin):
            print(f"!! cluster(s) {', '.join(map(str, thin.index))} have under 15% of their "
                  f"cells labelled -- their names rest on the markers alone")
        drift = reach[reach.drift.abs() > 5]
        if len(drift):
            print(f"!! cluster(s) {', '.join(map(str, drift.index))} take a very different "
                  f"share of the annotated vs unannotated sections -- the check does not "
                  f"transfer to those slides")

    # top differential genes per cluster, for the clusters markers cannot settle
    sc.tl.rank_genes_groups(A, "cluster", method="wilcoxon")
    top = pd.DataFrame({c: [g for g in A.uns["rank_genes_groups"]["names"][c][:15]]
                        for c in A.obs.cluster.cat.categories})
    top.to_csv(out.with_name(out.name + "_top_genes.tsv"), sep="\t", index=False)

    for colour in ["cluster"] + ([ "cell_type"] if "cell_type" in A.obs else []):
        fig, ax = plt.subplots(figsize=(8.5, 8.5))
        U = A.obsm["X_umap"]
        cats = A.obs[colour].value_counts()
        cats = cats[cats > 0]
        cmap = [c for nm in ("tab20", "tab20b", "tab20c")
                for c in [plt.get_cmap(nm)(i) for i in range(20)]]
        for c, (t, n) in zip(cmap, cats.items()):
            m = (A.obs[colour] == t).values
            ax.scatter(U[m, 0], U[m, 1], s=2, c=[c], alpha=0.4, linewidths=0,
                       rasterized=True, label=f"{t} ({n:,})")
        leg = ax.legend(frameon=False, fontsize=6.5, markerscale=5, loc="center left",
                        bbox_to_anchor=(1.01, 0.5), ncol=1 if len(cats) < 30 else 2)
        for h in leg.legend_handles:
            h.set_alpha(1.0)
        ax.set_xticks([]); ax.set_yticks([])
        ax.set_title(f"{args.tissue} — {colour}", fontsize=11)
        fig.savefig(out.with_name(f"{out.name}_umap_{colour}.png"), dpi=200,
                    bbox_inches="tight")
        plt.close(fig)

    # ---- marker score heatmap: the naming table as a picture
    import matplotlib.colors as mcolors
    M = mean.reindex(sorted(mean.index, key=int))
    fig, ax = plt.subplots(figsize=(0.62 * M.shape[1] + 3.2, 0.34 * M.shape[0] + 1.8))
    lim = float(np.nanmax(np.abs(M.to_numpy())))
    im = ax.imshow(M.to_numpy(), cmap="RdBu_r",
                   norm=mcolors.TwoSlopeNorm(0, -lim, lim), aspect="auto")
    ax.set_xticks(range(M.shape[1])); ax.set_xticklabels(M.columns, rotation=40, ha="right",
                                                        fontsize=8)
    ax.set_yticks(range(M.shape[0]))
    ax.set_yticklabels([f"{c}  (n={size[c]:,})" for c in M.index], fontsize=8)
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            v = M.iat[i, j]
            if not np.isnan(v) and abs(v) > lim * 0.28:
                ax.text(j, i, f"{v:.1f}", ha="center", va="center", fontsize=6.5,
                        color="white" if abs(v) > lim * 0.6 else "black")
    fig.colorbar(im, ax=ax, shrink=.6, label="mean marker score")
    ax.set_title(f"{args.tissue} — cluster x marker set  (grey = no genes on panel)",
                 fontsize=10)
    fig.tight_layout()
    fig.savefig(out.with_name(out.name + "_markers.png"), dpi=200, bbox_inches="tight")
    plt.close(fig)

    # ---- is any cluster just one slide? per-section share, the check that replaces
    # clustering section by section. A cluster concentrated in one section is a batch
    # artefact, not a cell type.
    ct = pd.crosstab(A.obs.cluster, A.obs.section)
    share = ct.div(ct.sum(1), axis=0)
    top = pd.DataFrame({"cells": ct.sum(1), "n_sections": (ct > 0).sum(1),
                        "top_section": share.idxmax(1),
                        "top_share": share.max(1).round(2)})
    top.to_csv(out.with_name(out.name + "_by_section.tsv"), sep="\t")
    print("\ncluster spread across sections (top_share near 1.0 = one slide only):")
    print(top.to_string())
    single = top[top.top_share > 0.5]
    if len(single):
        print(f"!! {len(single)} cluster(s) are >50% one section -- treat as batch, not biology")

    # ---- cells in real space, largest section, coloured by cluster
    if {"x", "y"}.issubset(A.obs.columns):
        sec = A.obs.section.value_counts().index[0]
        m = (A.obs.section == sec).values
        fig, ax = plt.subplots(figsize=(8, 8))
        cmapl = [c for nm in ("tab20", "tab20b", "tab20c")
                 for c in [plt.get_cmap(nm)(i) for i in range(20)]]
        for c, cl in zip(cmapl, sorted(A.obs.cluster.cat.categories, key=int)):
            k = m & (A.obs.cluster == cl).values
            if k.sum():
                ax.scatter(A.obs.x[k], A.obs.y[k], s=3, c=[c], alpha=.6, linewidths=0,
                           rasterized=True, label=f"{cl} ({k.sum():,})")
        leg = ax.legend(frameon=False, fontsize=7, markerscale=4, loc="center left",
                        bbox_to_anchor=(1.01, 0.5))
        for h in leg.legend_handles:
            h.set_alpha(1.0)
        ax.invert_yaxis(); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
        ax.set_title(f"{sec} — cells in the detected regions, by cluster", fontsize=10)
        fig.savefig(out.with_name(out.name + "_spatial.png"), dpi=200, bbox_inches="tight")
        plt.close(fig)
        print(f"spatial map drawn for {sec}")

    print(f"\nwrote {out.name}_names.tsv  <- FILL IN THE `name` COLUMN, then run apply")
    print(f"also: _marker_scores.tsv, _top_genes.tsv, _clusters.tsv, _umap_*.png"
          + (", _vs_expert.tsv" if (A.obs.cell_type != 'not annotated (no reference for this tissue)').any() else ""))


if __name__ == "__main__":
    main()
