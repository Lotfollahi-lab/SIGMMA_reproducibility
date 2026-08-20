"""Tile-level UMAP, with and without batch correction, side by side.

Carlo's plan (meeting 2026-08-19) steps 1, 3, 4 and 5 in one figure:

  row 1   raw            L2-normalised only (the bank already is). Does the embedding organise
                         tiles by SECTION (batch) or by biology?
  row 2   centred        each section's mean vector subtracted. A rigid per-slide translation:
                         within-section geometry is preserved EXACTLY, only between-section
                         relationships change.
                         CAUTION, and it is the opposite of what you would expect: this row
                         over-corrects on THIS corpus. Subtracting a section's mean assumes that
                         mean is a pure batch offset, which holds only if every section has a
                         similar composition. Ours run from 0% to 65.8% aggregate, so on a
                         lymphoid-rich slide the mean sits near the AGGREGATE centroid and
                         centring subtracts the biology along with the batch. Read row 2 as a
                         diagnostic rung, never as the production correction.
  row 3   harmony        iterative correction on the batch key. Nominally the strongest and the
                         one that can quietly take the biology with the batch -- but because it
                         corrects WITHIN soft clusters rather than globally, it is partly
                         composition-aware, and on this corpus it is the SAFER of the two. That
                         is what the numbers show: harmony held purity at 0.328 while more than
                         doubling cross-section mixing; centring gave up more purity for less
                         mixing. Computed from X_pca, independently of row 2.

  columns   section · lymphoid fraction · B fraction · pipeline lymphoid score

  The 4th column is the DETECTION PIPELINE's own score (--col4 score, the default), not the
  aggregate/background/unlabelled class. Two reasons. The class was only column 2 thresholded
  at --lymphoid-frac, so it carried no new information; and it is undefined on tiles with
  fewer than --min-labelled annotated cells, which is most of them. The pipeline score needs
  only expression, so it is defined on EVERY tile and the panel has no blank points.
  Pass --col4 class for the old behaviour. The class is still computed either way, because
  the purity metric below is defined on it.

Read it as: if the raw row separates by section, correction is needed. If the corrected row
mixes sections while KEEPING the lymphoid/B structure, correction worked. If the lymphoid
structure disappears too, it over-corrected — which is the failure that matters.

D15's trap applies: never correct on the variable you intend to show conservation across.
Correct on section or patient, never on tissue or disease.

  python tile_umap.py --tissue renal_cell_carcinoma \
      --donated /nfs/team361/cl35/Mintflow/adata_st.h5ad --max-sections 12
"""
import argparse
import re

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad
from pathlib import Path

import tls_common as tc
# the DETECTION pipeline's own scorer, imported so the two cannot drift apart
from detect_tls_section import signature_score

LYMPH = re.compile(r"(B lymph|T lymph|plasma|B cell|T cell|lymphocyte|NK)", re.I)
BCELL = re.compile(r"(^|[^a-z])B[ _-]?(lymph|cell)", re.I)


def h5_obs(path, col):
    with h5py.File(path, "r") as h:
        if col not in h["obs"]:
            return None
        n = h["obs"][col]
        if isinstance(n, h5py.Group):
            cats = [c.decode() if isinstance(c, bytes) else str(c) for c in n["categories"][:]]
            return np.array([cats[c] if 0 <= c < len(cats) else "" for c in n["codes"][:]])
        return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in n[:]])


def cell_ids(sp):
    with h5py.File(sp, "r") as h:
        k = h["obs"].attrs.get("_index", "_index")
        k = k.decode() if isinstance(k, bytes) else k
        return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in h["obs"][k][:]])


def bank_section(tissue, section, keys):
    with h5py.File(tc.bank_dir / f"{tissue}.h5", "r") as h:
        sid = np.array([v.decode() if isinstance(v, bytes) else str(v) for v in h["section_id"][:]])
        idx = np.where(sid == section)[0]
        if idx.size == 0:
            return None
        xs, ys = h["x_start"][idx].astype(int), h["y_start"][idx].astype(int)
        blocks = []
        for k in keys:
            E = h[k][idx].astype(np.float32)
            n = np.linalg.norm(E, axis=1, keepdims=True)
            blocks.append(E / np.where(n > 0, n, 1.0))
    return xs, ys, np.hstack(blocks)


def harmony(A, basis, key, seed=0):
    import harmonypy
    z = np.asarray(harmonypy.run_harmony(A.obsm[basis].astype(np.float64), A.obs, key,
                                         random_state=seed, max_iter_harmony=50).Z_corr)
    return (z.T if z.shape[0] != A.n_obs else z).astype(np.float32)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--tissue", required=True)
    p.add_argument("--donated")
    p.add_argument("--section-col", default="batch_renamed")
    p.add_argument("--label-col", default="level_3_cell_type")
    p.add_argument("--cell-id-col", default="cell_id")
    p.add_argument("--keys", default="image_emb_macro,st_emb_macro")
    p.add_argument("--correct", default="raw,centred,harmony",
                   help="comma-separated rows to draw: raw · centred · harmony")
    p.add_argument("--batch-key", default="section",
                   help="what to correct on. NEVER tissue or disease — see D15")
    p.add_argument("--max-sections", type=int, default=12)
    p.add_argument("--min-labelled", type=int, default=10)
    p.add_argument("--lymphoid-frac", type=float, default=0.5)
    p.add_argument("--col4", default="score", choices=["score", "class"],
                   help="last column: 'score' = the detection pipeline's continuous lymphoid "
                        "score, defined on every tile; 'class' = the annotation-derived "
                        "aggregate/background/unlabelled call, which is just column 2 thresholded.")
    p.add_argument("--signature", default="lymphoid", choices=["lymphoid", "tls"])
    p.add_argument("--score", default="mean",
                   choices=["mean", "score_genes", "score_genes_prop"],
                   help="D19 RESOLVED: mean. score_genes is wrong on a targeted panel.")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--out")
    args = p.parse_args()
    keys = [k.strip() for k in args.keys.split(",") if k.strip()]

    corpus = tc.load_corpus()
    secs = corpus[corpus["tissue"] == args.tissue]["sample_name"].tolist()[:args.max_sections]
    d_sec = d_lab = d_cid = None
    if args.donated:
        d_sec = h5_obs(args.donated, args.section_col)
        d_lab = h5_obs(args.donated, args.label_col)
        d_cid = h5_obs(args.donated, args.cell_id_col)

    rows, embs = [], []
    for sec in secs:
        b = bank_section(args.tissue, sec, keys)
        if b is None:
            print(f"  {sec}: not in the bank"); continue
        xs, ys, E = b
        t = pd.DataFrame({"x_start": xs, "y_start": ys, "section": sec})
        t["lymph_frac"] = np.nan; t["B_frac"] = np.nan; t["n_lab"] = 0
        t["sig"] = np.nan
        crow = corpus[corpus["sample_name"] == sec]
        sp = (crow.iloc[0]["spatial_h5"]
              if not crow.empty and not pd.isna(crow.iloc[0].get("spatial_h5")) else None)
        if sp is not None:
            xy, names, X = tc.read_spatial(sp)
            # The detection pipeline's own lymphoid score, same genes and same arithmetic
            # (D19: --score mean). Unlike lymph_frac this needs only expression, so it is
            # defined on EVERY tile -- including the ones with too few labelled cells to class.
            genes = [g for g in tc.load_tls_signature(args.signature) if g in set(names)]
            cs = signature_score(X, names, genes, args.score, args.seed)
            sg = (pd.DataFrame({"x_start": (xy[:, 0] // tc.fov).astype(int) * tc.fov,
                                "y_start": (xy[:, 1] // tc.fov).astype(int) * tc.fov,
                                "s": cs})
                  .groupby(["x_start", "y_start"])["s"].mean().reset_index()
                  .rename(columns={"s": "sig_"}))
            t = t.drop(columns=["sig"]).merge(sg, on=["x_start", "y_start"], how="left")
            t = t.rename(columns={"sig_": "sig"})
            print(f"  {sec}: scored {len(genes)} of "
                  f"{len(tc.load_tls_signature(args.signature))} {args.signature} genes")
        if d_sec is not None and sp is not None:
            m = d_sec == sec
            if m.sum():
                lab = pd.Series(d_lab[m], index=d_cid[m])
                lab = lab[~lab.index.duplicated()].reindex(cell_ids(sp))
                d = pd.DataFrame({"tx": (xy[:, 0] // tc.fov).astype(int) * tc.fov,
                                  "ty": (xy[:, 1] // tc.fov).astype(int) * tc.fov,
                                  "lab": lab.values})
                d["l"] = d["lab"].fillna("").str.contains(LYMPH)
                d["b"] = d["lab"].fillna("").str.contains(BCELL)
                g = d.groupby(["tx", "ty"])
                comp = pd.DataFrame({"n_lab": g["lab"].apply(lambda s: s.notna().sum()),
                                     "n_l": g["l"].sum(), "n_b": g["b"].sum()}).reset_index()
                comp = comp.rename(columns={"tx": "x_start", "ty": "y_start"})
                t = t.drop(columns=["lymph_frac", "B_frac", "n_lab"]).merge(
                    comp, on=["x_start", "y_start"], how="left")
                ok = t["n_lab"].fillna(0) >= args.min_labelled
                t["lymph_frac"] = np.where(ok, t["n_l"] / t["n_lab"].clip(lower=1), np.nan)
                t["B_frac"] = np.where(ok, t["n_b"] / t["n_lab"].clip(lower=1), np.nan)
        rows.append(t); embs.append(E)
        print(f"  {sec}: {len(t):,} tiles, "
              f"{int((t['lymph_frac'] >= args.lymphoid_frac).sum())} aggregate")

    if not rows:
        raise SystemExit("no tiles — check the tissue name and the bank")
    T = pd.concat(rows, ignore_index=True)
    E = np.vstack(embs)
    T["class"] = np.where(T["lymph_frac"] >= args.lymphoid_frac, "aggregate",
                          np.where(T["lymph_frac"].notna(), "background", "unlabelled"))
    print(f"\n{len(T):,} tiles · {T.section.nunique()} sections · {E.shape[1]}-D\n"
          + T["class"].value_counts().to_string())

    ok = T["sig"].notna() & T["lymph_frac"].notna()
    if ok.sum() > 20:
        from scipy.stats import spearmanr
        rho = spearmanr(T.loc[ok, "sig"], T.loc[ok, "lymph_frac"]).statistic
        agg_ok = T.loc[ok, "class"] == "aggregate"
        print(f"\npipeline score vs annotation, on the {int(ok.sum()):,} tiles where both exist:"
              f"\n  spearman rho = {rho:.3f}"
              f"\n  median score, aggregate tiles  = {T.loc[ok & agg_ok, 'sig'].median():.4f}"
              f"\n  median score, background tiles = {T.loc[ok & ~agg_ok, 'sig'].median():.4f}")
    print(f"  pipeline score defined on {int(T['sig'].notna().sum()):,} of {len(T):,} tiles; "
          f"annotation on {int(T['lymph_frac'].notna().sum()):,}")

    A = ad.AnnData(E, obs=T.reset_index(drop=True))
    sc.pp.pca(A, n_comps=min(30, E.shape[1] - 1), random_state=args.seed)
    embeddings, reps = {}, {}
    for tag in [t.strip() for t in args.correct.split(",") if t.strip()]:
        rep = "X_pca"
        if tag == "centred":
            if A.obs[args.batch_key].nunique() < 2:
                print("only one batch — skipping centring"); continue
            P = A.obsm["X_pca"].copy()
            for b in A.obs[args.batch_key].unique():          # subtract each slide's mean
                m = (A.obs[args.batch_key] == b).to_numpy()
                P[m] -= P[m].mean(0)
            A.obsm["X_c"] = P; rep = "X_c"
        elif tag == "harmony":
            if A.obs[args.batch_key].nunique() < 2:
                print("only one batch — skipping harmony"); continue
            A.obsm["X_h"] = harmony(A, "X_pca", args.batch_key, args.seed); rep = "X_h"
        sc.pp.neighbors(A, use_rep=rep, n_neighbors=15, random_state=args.seed, key_added=tag)
        sc.tl.umap(A, neighbors_key=tag, random_state=args.seed)
        embeddings[tag] = A.obsm["X_umap"].copy()
        reps[tag] = rep

    # quantify each row, so "the lymphoid tiles look grouped" becomes a number.
    # UMAP invents apparent structure, so these are computed in the CORRECTED SPACE the
    # neighbour graph was built from, never on the 2-D coordinates.
    from sklearn.neighbors import NearestNeighbors
    lab = A.obs["class"].to_numpy()
    sect = A.obs["section"].to_numpy()
    agg = lab == "aggregate"
    say = []
    print("\n" + "=" * 78)
    print(f"{'row':<10} {'agg purity':>12} {'(chance)':>10} {'cross-section':>15} {'AUROC':>8}")
    for tag, rep in reps.items():
        Z = A.obsm[rep]
        k = min(16, len(Z))
        nn = NearestNeighbors(n_neighbors=k).fit(Z)
        _, ind = nn.kneighbors(Z)
        ind = ind[:, 1:]                                   # drop self
        # conservation: are an aggregate tile's neighbours also aggregates?
        pur = agg[ind].mean(1)[agg].mean() if agg.sum() else np.nan
        chance = agg.mean()
        # mixing: what fraction of neighbours come from a DIFFERENT section?
        cross = (sect[ind] != sect[:, None]).mean()
        # and the supervised check, in the same space
        auc = np.nan
        if agg.sum() >= 10 and (~agg).sum() >= 10:
            from sklearn.linear_model import LogisticRegression
            from sklearn.model_selection import LeaveOneGroupOut, cross_val_score
            m = lab != "unlabelled"
            # GROUP BY SECTION. A plain cv=5 leaks badly here: adjacent 128 um tiles
            # inside one aggregate are near-duplicates, so random folds put a tile's own
            # neighbours in the training set and the score reports memorisation. That bug
            # reported H&E at 0.976 when the leave-one-section-out truth is 0.760 (D24).
            g = sect[m]
            cv = LeaveOneGroupOut() if len(set(g)) > 1 else 5
            auc = cross_val_score(LogisticRegression(max_iter=2000, class_weight="balanced"),
                                  Z[m], agg[m], groups=g, cv=cv, scoring="roc_auc").mean()
        line = f"{tag:<10} {pur:>12.3f} {chance:>10.3f} {cross:>15.3f} {auc:>8.3f}"
        print(line); say.append(line)
    print("\nagg purity  fraction of an aggregate tile's 15 neighbours that are also aggregates")
    print("            -- compare against (chance) = the overall aggregate rate")
    print("cross-section  fraction of neighbours from a DIFFERENT slide. Higher = better mixed")
    print("AUROC       supervised check in the same space, LEAVE-ONE-SECTION-OUT.")
    print("            Never random k-fold: neighbouring tiles would leak across folds.")
    print("=" * 78 + "\n")

    last = ("sig", "viridis") if args.col4 == "score" else ("class", None)
    cols = [("section", None), ("lymph_frac", "magma_r"), ("B_frac", "magma_r"), last]
    fig, axes = plt.subplots(len(embeddings), 4, figsize=(21, 5.4*len(embeddings)), squeeze=False)
    for r, (tag, U) in enumerate(embeddings.items()):
        for c, (col, cmap) in enumerate(cols):
            ax = axes[r][c]
            if cmap:
                v = A.obs[col].to_numpy(dtype=float)
                ok = ~np.isnan(v)
                ax.scatter(U[~ok, 0], U[~ok, 1], s=1.5, c="#EEE9E7", linewidths=0)
                sc_ = ax.scatter(U[ok, 0], U[ok, 1], s=2.5, c=v[ok], cmap=cmap, linewidths=0,
                                 vmin=0, vmax=max(np.nanpercentile(v, 99), 1e-6))
                plt.colorbar(sc_, ax=ax, fraction=0.035, pad=0.02)
            else:
                vals = A.obs[col].astype(str)
                order = (["unlabelled", "background", "aggregate"] if col == "class"
                         else list(pd.unique(vals)))
                pal = {"aggregate": "#6D2E46", "background": "#C9C2C6", "unlabelled": "#EEE9E7"}
                for i, u in enumerate(order):
                    k = (vals == u).to_numpy()
                    if not k.any():
                        continue
                    ax.scatter(U[k, 0], U[k, 1], s=3 if col == "class" else 2,
                               c=pal.get(u, plt.get_cmap("tab20")(i % 20)), linewidths=0,
                               label=f"{u} ({k.sum():,})")
                if col == "class" or vals.nunique() <= 14:
                    ax.legend(fontsize=6.5, markerscale=3, frameon=False, loc="best")
            nice = {"sig": f"pipeline {args.signature} score ({args.score})",
                    "lymph_frac": "lymphoid fraction (annotation)",
                    "B_frac": "B fraction (annotation)"}.get(col, col)
            ax.set_title(f"{tag}  ·  {nice}", fontsize=11)
            ax.set_xticks([]); ax.set_yticks([])
    fig.suptitle(f"{args.tissue} · tile UMAP on {' + '.join(keys)} · "
                 f"harmony batch key = {args.batch_key} · {len(T):,} tiles", fontsize=13)
    fig.tight_layout()
    out = args.out or str(tc.out_root / "plots" / "umap" / f"{args.tissue}_tiles.png")
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=150, bbox_inches="tight")
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
