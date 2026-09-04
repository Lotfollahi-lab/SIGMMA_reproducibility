"""How much of a donated annotation is actually a confident call?

`inspect_annotations.py` answers *what labels exist*. This answers *how far to trust
them* -- needed because the liver object was donated as PRELIMINARY (DATA_INVENTORY),
which so far is the owner's word and not a measurement. Every number below is
computable from the file itself, so the claim stops being hearsay.

Six independent lines of evidence, cheapest first:

  1. Unassigned vocabulary -- share of cells parked in Unknown/Doublet/Mixed/LowQual
     style categories at each level. A label set that needs a big junk drawer is not
     finished.
  2. Low-quality flag -- its prevalence, and crossed against the level-1 label, so we
     see whether the populations WE need (B/T) are disproportionately flagged.
  3. Hierarchy integrity -- L3 -> L2 -> L1 should be a tree. A child with two parents
     means the levels were edited independently and disagree.
  4. Resolution depth -- fraction of cells whose finer label just repeats the coarser
     one. Those cells have no subtype call, only the appearance of one.
  5. Over-cluster purity -- per over-cluster top-label share, and how many clusters a
     single label is scattered across. Labels painted onto clusters inherit the
     clustering's mistakes.
  6. Broad-score consistency -- where per-lineage score columns exist, does the assigned
     label match the argmax score, and by what margin? The most direct confidence
     measure the object carries.

Optional, and the only parts that read anything but obs:
  --knn      label agreement among each cell's k nearest neighbours in the scVI latent
             (on a subsample). Disagreement here is confusion the labels hide.
  --markers  fraction of cells carrying ZERO transcripts of their own lineage marker.
             One chunked pass over X; on Xenium this is the check a pathologist asks for.

Obs-only mode holds obs in memory and never touches X.

  python annotation_confidence.py PATH --out confidence_liver.md
  python annotation_confidence.py PATH --knn --markers --out confidence_liver.md
"""
import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd

# Categories that mean "we could not call this cell", not a cell type.
unassigned_pat = re.compile(
    r"(unknown|unassign|unlabel|undefin|ambig|doublet|multiplet|mixed|mix_|junk|debris|"
    r"artefact|artifact|low[ _-]?qual|lowq|poor|fail|discard|remove|exclude|other|"
    r"^na$|^nan$|^none$|^\?+$|to[ _-]?be|tbd)", re.I)

lowqual_pat = re.compile(r"(low[ _-]?qual|lowq|bad[ _-]?cell|outlier|discard|exclude|"
                         r"fail|flag|keep|pass[ _-]?qc|cell[ _-]?status)", re.I)
level_pat = re.compile(r"(l1|l2|l3|level[ _-]?[123]|lvl[ _-]?[123]|broad|fine|coarse|"
                       r"celltype|cell_type|annot)", re.I)
cluster_pat = re.compile(r"(overcluster|over_cluster|cluster|leiden|louvain)", re.I)
score_pat = re.compile(r"(score|prob|posterior|logit|conf)", re.I)

# Lineage tokens used to (a) map score columns onto labels and (b) pick marker genes.
# Xenium 5K panel names; probe counts are low for some, so ZERO counts is the only
# safe per-cell statement (see RUNBOOK "probe sets per gene").
lineage_markers = {
    "b":        ["MS4A1", "CD79A", "CD79B", "CD19"],
    "plasma":   ["MZB1", "DERL3", "JCHAIN", "XBP1"],
    "t":        ["CD3D", "CD3E", "CD2", "TRAC"],
    "nk":       ["NKG7", "GNLY", "KLRD1"],
    "myeloid":  ["LYZ", "CD68", "ITGAX", "CSF1R"],
    "endo":     ["PECAM1", "VWF", "CDH5"],
    "fibro":    ["COL1A1", "DCN", "PDGFRB"],
    "hepato":   ["ALB", "APOA1", "TTR", "HNF4A"],
    "cholang":  ["KRT7", "KRT19", "EPCAM"],
}
lineage_alias = {
    "b": ["b cell", "b_cell", "bcell", "b-cell", "naive b", "memory b", "germinal"],
    "plasma": ["plasma"],
    "t": ["t cell", "t_cell", "tcell", "t-cell", "cd4", "cd8", "treg", "tfh"],
    "nk": ["nk"],
    "myeloid": ["myeloid", "macrophage", "mono", "kupffer", "dc", "neutro"],
    "endo": ["endo", "lsec", "vascular"],
    "fibro": ["fibro", "stellate", "mesenchym", "stroma", "pericyte"],
    "hepato": ["hepato", "hep_"],
    "cholang": ["cholang", "bec", "biliary", "duct"],
}


def md(fh, s=""):
    print(s, flush=True)
    fh.write(s + "\n")
    fh.flush()          # a killed job still leaves every finished section on disk


def as_str(col):
    """Categorical-safe string view without materialising a giant object array twice."""
    if isinstance(col.dtype, pd.CategoricalDtype):
        return col.astype(str)
    return col.astype(str)


def pick(cols, pat, numeric=None, obs=None):
    out = []
    for c in cols:
        if not pat.search(str(c)):
            continue
        if numeric is not None:
            is_num = pd.api.types.is_numeric_dtype(obs[c])
            if is_num != numeric:
                continue
        out.append(c)
    return out


def lineage_of(text):
    """Which lineage token a label / score name refers to, or None if it is not one."""
    t = str(text).lower()
    hits = [lin for lin, keys in lineage_alias.items() if any(k in t for k in keys)]
    if len(hits) == 1:
        return hits[0]
    # 'b' aliases are short and collide ('fibro' contains no 'b cell', but be careful):
    # prefer the longest alias match when several fire.
    if hits:
        best, best_len = None, -1
        for lin in hits:
            for k in lineage_alias[lin]:
                if k in t and len(k) > best_len:
                    best, best_len = lin, len(k)
        return best
    return None


# ---------------------------------------------------------------- evidence 1: junk drawer
def unassigned_share(obs, label_cols, fh):
    md(fh, "## 1. Unassigned vocabulary\n")
    md(fh, "Cells parked in a non-celltype category. A large share is the annotation "
           "declaring its own incompleteness.\n")
    rows = []
    for c in label_cols:
        s = as_str(obs[c])
        vc = s.value_counts(dropna=False)
        bad = [k for k in vc.index if unassigned_pat.search(str(k))]
        n_bad = int(vc[bad].sum()) if bad else 0
        rows.append({"column": c, "levels": int(vc.size),
                     "unassigned_categories": len(bad),
                     "cells_unassigned": n_bad,
                     "pct": 100 * n_bad / max(len(s), 1),
                     "which": ", ".join(map(str, bad[:8]))})
    t = pd.DataFrame(rows).sort_values("pct", ascending=False)
    md(fh, "```"); md(fh, t.to_string(index=False, float_format="%.2f")); md(fh, "```\n")
    return t


# ------------------------------------------------------------------ evidence 2: QC flag
def qc_flag(obs, flag_cols, label_cols, fh):
    md(fh, "## 2. Low-quality / status flags\n")
    if not flag_cols:
        md(fh, "No flag-like column found — but the filename says `lowqual`, so ask "
               "which column encodes it.\n")
        return
    for c in flag_cols:
        vc = as_str(obs[c]).value_counts(dropna=False)
        md(fh, f"**`{c}`**\n"); md(fh, "```"); md(fh, vc.to_string()); md(fh, "```\n")
        # Crossed against the coarsest label: are B/T cells flagged more than average?
        if label_cols and vc.size <= 6:
            lab = label_cols[0]
            ct = pd.crosstab(as_str(obs[lab]), as_str(obs[c]), normalize="index") * 100
            md(fh, f"Share of each `{lab}` label falling in each `{c}` state (row %):\n")
            md(fh, "```"); md(fh, ct.round(1).to_string()); md(fh, "```\n")


# --------------------------------------------------------------- evidence 3: is it a tree
def hierarchy(obs, ordered, fh):
    md(fh, "## 3. Hierarchy integrity\n")
    if len(ordered) < 2:
        md(fh, "Fewer than two level columns identified — nothing to check.\n")
        return
    md(fh, f"Assuming coarse→fine order: {' → '.join(f'`{c}`' for c in ordered)}\n")
    for parent, child in zip(ordered, ordered[1:]):
        pair = pd.DataFrame({"p": as_str(obs[parent]), "c": as_str(obs[child])})
        np_per_child = pair.groupby("c", observed=True)["p"].nunique()
        multi = np_per_child[np_per_child > 1].sort_values(ascending=False)
        n_cells_multi = int(pair["c"].isin(multi.index).sum())
        md(fh, f"- `{child}` under `{parent}`: **{len(multi)} of {np_per_child.size} "
               f"child labels have more than one parent**, covering {n_cells_multi:,} cells "
               f"({100*n_cells_multi/max(len(pair),1):.1f}%).")
        if len(multi):
            md(fh, "")
            md(fh, "```"); md(fh, multi.head(15).to_string()); md(fh, "```")
    md(fh, "")


# ------------------------------------------------------------ evidence 4: how deep is it
def resolution_depth(obs, ordered, fh):
    md(fh, "## 4. Resolution depth\n")
    md(fh, "Cells whose finer label only repeats the coarser one have no subtype call.\n")
    for parent, child in zip(ordered, ordered[1:]):
        p, c = as_str(obs[parent]), as_str(obs[child])
        same = int((p.values == c.values).sum())
        # also catch 'X' -> 'X_other' / 'X unclassified'
        echo = np.array([str(b).lower().startswith(str(a).lower())
                         for a, b in zip(p.values[:200_000], c.values[:200_000])])
        md(fh, f"- `{child}` identical to `{parent}` for **{same:,} cells "
               f"({100*same/max(len(p),1):.1f}%)**; prefix-of-parent in the first "
               f"{echo.size:,} cells: {100*echo.mean():.1f}%")
    md(fh, "")


# ----------------------------------------------------------- evidence 5: cluster purity
def cluster_purity(obs, cluster_cols, label_cols, fh, impure_at=0.7):
    md(fh, "## 5. Over-cluster purity\n")
    if not cluster_cols or not label_cols:
        md(fh, "No cluster column or no label column — skipped.\n")
        return
    clu = cluster_cols[0]
    md(fh, f"Using cluster column `{clu}`. Labels assigned per over-cluster inherit "
           f"whatever the clustering got wrong.\n")
    for lab in label_cols:
        d = pd.DataFrame({"k": as_str(obs[clu]), "y": as_str(obs[lab])})
        g = d.groupby("k", observed=True)["y"]
        top = g.agg(lambda s: s.value_counts().iloc[0] / len(s))
        size = g.size()
        impure = top[top < impure_at]
        cells_impure = int(size[impure.index].sum())
        spread = d.groupby("y", observed=True)["k"].nunique().sort_values(ascending=False)
        md(fh, f"**`{lab}`** — median cluster purity {100*top.median():.1f}%, "
               f"{len(impure)}/{top.size} clusters below {100*impure_at:.0f}% "
               f"({cells_impure:,} cells, {100*cells_impure/max(len(d),1):.1f}%)")
        md(fh, "")
        md(fh, "Least pure clusters:\n")
        md(fh, "```")
        md(fh, pd.DataFrame({"purity": (100*top).round(1), "n_cells": size})
             .sort_values("purity").head(10).to_string())
        md(fh, "```\n")
        md(fh, "Labels scattered over the most clusters:\n")
        md(fh, "```"); md(fh, spread.head(10).to_string()); md(fh, "```\n")


# ------------------------------------------------------ evidence 6: scores vs the label
def score_consistency(obs, score_cols, label_cols, fh):
    md(fh, "## 6. Broad-score consistency\n")
    if len(score_cols) < 2:
        md(fh, "Fewer than two numeric score columns found — skipped. If the "
               "`broadscores` in the filename live in `obsm`, say so and this section "
               "can read them from there instead.\n")
        return
    md(fh, f"Score panel ({len(score_cols)}): `{'`, `'.join(map(str, score_cols))}`\n")
    mapping = {c: lineage_of(c) for c in score_cols}
    md(fh, "Score column → lineage token (eyeball this; the comparison is only as good "
           "as this mapping):\n")
    md(fh, "```")
    md(fh, pd.Series({k: str(v) for k, v in mapping.items()}).to_string())
    md(fh, "```\n")
    S = obs[score_cols].to_numpy(dtype=float)
    order = np.argsort(-S, axis=1)
    top1 = np.asarray(score_cols, dtype=object)[order[:, 0]]
    margin = S[np.arange(S.shape[0]), order[:, 0]] - S[np.arange(S.shape[0]), order[:, 1]]
    md(fh, "Top-1 minus top-2 score margin — a margin near zero is a coin flip:\n")
    md(fh, "```")
    md(fh, pd.Series(margin).describe(percentiles=[.05, .25, .5, .75, .95]).to_string())
    md(fh, "```\n")
    top1_lin = pd.Series([mapping.get(c) for c in top1])
    for lab in label_cols:
        lab_lin = pd.Series([lineage_of(x) for x in as_str(obs[lab])])
        both = lab_lin.notna() & top1_lin.notna()
        if not both.any():
            md(fh, f"- `{lab}`: no label mapped onto a scored lineage — cannot compare.")
            continue
        agree = (lab_lin[both].values == top1_lin[both].values)
        md(fh, f"- `{lab}`: label and argmax-score lineage agree for "
               f"**{100*agree.mean():.1f}%** of the {int(both.sum()):,} comparable cells.")
        dis = pd.crosstab(lab_lin[both], top1_lin[both])
        md(fh, "")
        md(fh, "```"); md(fh, dis.to_string()); md(fh, "```\n")


# ------------------------------------------------------------------ optional: kNN purity
def knn_purity(path, obs, label_cols, fh, n_sub, k, seed=0):
    md(fh, "## 7. Latent-space kNN label agreement\n")
    try:
        import h5py
        with h5py.File(path, "r") as h:
            keys = list(h["obsm"].keys()) if "obsm" in h else []
            latent = next((x for x in keys if re.search(r"scvi|latent|X_pca", str(x), re.I)),
                          None)
            if latent is None:
                md(fh, f"No scVI/latent key in `obsm` (found: {keys}) — skipped.\n")
                return
            n = h["obsm"][latent].shape[0]
            rng = np.random.default_rng(seed)
            idx = np.sort(rng.choice(n, size=min(n_sub, n), replace=False))
            Z = h["obsm"][latent][idx, :]
        md(fh, f"`obsm/{latent}`, {Z.shape[1]} dims, {Z.shape[0]:,}-cell subsample, k={k}.\n")
        from sklearn.neighbors import NearestNeighbors
        nn = NearestNeighbors(n_neighbors=k + 1).fit(Z)
        _, ind = nn.kneighbors(Z)
        ind = ind[:, 1:]
        for lab in label_cols:
            y = as_str(obs[lab]).to_numpy()[idx]
            same = (y[ind] == y[:, None]).mean(axis=1)
            md(fh, f"- `{lab}`: mean neighbour agreement **{100*same.mean():.1f}%**; "
                   f"{100*(same < 0.5).mean():.1f}% of cells disagree with the majority "
                   f"of their own neighbourhood.")
        md(fh, "")
    except Exception as e:
        md(fh, f"kNN check failed ({e}) — skipped.\n")


# ----------------------------------------------------------------- optional: markers in X
def marker_support(path, obs, label_cols, fh, block=200_000):
    md(fh, "## 8. Marker support per label\n")
    md(fh, "Fraction of cells assigned to a lineage that carry **zero** transcripts of "
           "any of its markers. Zero is the only safe per-cell statement on a panel with "
           "2-4 probes per gene.\n")
    try:
        import h5py
        with h5py.File(path, "r") as h:
            vidx = h["var"].attrs.get("_index", "_index")
            vidx = vidx.decode() if isinstance(vidx, bytes) else vidx
            genes = [x.decode() if isinstance(x, bytes) else str(x) for x in h["var"][vidx][:]]
            gpos = {g: i for i, g in enumerate(genes)}
            want = {lin: [gpos[g] for g in gs if g in gpos]
                    for lin, gs in lineage_markers.items()}
            want = {k: v for k, v in want.items() if v}
            missing = {lin: [g for g in gs if g not in gpos]
                       for lin, gs in lineage_markers.items()}
            md(fh, "Markers absent from the panel (ignored): "
                   + ", ".join(f"{k}: {v}" for k, v in missing.items() if v) + "\n")
            cols = sorted({i for v in want.values() for i in v})
            colpos = {c: j for j, c in enumerate(cols)}
            X = h["X"]
            n_obs = obs.shape[0]
            hits = np.zeros((n_obs, len(cols)), dtype=np.float32)
            if isinstance(X, h5py.Dataset):                      # dense
                for s in range(0, n_obs, block):
                    hits[s:s+block] = X[s:s+block, cols]
            else:                                                # CSR
                indptr = X["indptr"][:]
                for s in range(0, n_obs, block):
                    e = min(s + block, n_obs)
                    lo, hi = int(indptr[s]), int(indptr[e])
                    if hi == lo:
                        continue
                    ind = X["indices"][lo:hi]
                    dat = X["data"][lo:hi]
                    rows = np.repeat(np.arange(s, e), np.diff(indptr[s:e+1]))
                    keep = np.isin(ind, cols)
                    if keep.any():
                        r = rows[keep] - s
                        c = np.array([colpos[i] for i in ind[keep]])
                        hits[s + r, c] = dat[keep]
        for lab in label_cols:
            y = as_str(obs[lab])
            lin = pd.Series([lineage_of(v) for v in y])
            rows = []
            for l, gidx in want.items():
                m = (lin == l).to_numpy()
                if m.sum() == 0:
                    continue
                sub = hits[m][:, [colpos[i] for i in gidx]]
                zero = (sub.sum(axis=1) == 0).mean()
                rows.append({"lineage": l, "cells": int(m.sum()),
                             "pct_zero_marker": 100 * zero,
                             "markers": ", ".join(genes[i] for i in gidx)})
            if rows:
                md(fh, f"**`{lab}`**\n")
                md(fh, "```")
                md(fh, pd.DataFrame(rows).to_string(index=False, float_format="%.1f"))
                md(fh, "```\n")
    except Exception as e:
        md(fh, f"Marker check failed ({e}) — skipped.\n")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("path")
    p.add_argument("--levels", nargs="*", default=None,
                   help="label columns, coarse to fine (overrides auto-detection)")
    p.add_argument("--cluster", default=None, help="over-cluster column")
    p.add_argument("--knn", action="store_true", help="latent kNN agreement (subsampled)")
    p.add_argument("--knn-cells", type=int, default=50_000)
    p.add_argument("--k", type=int, default=15)
    p.add_argument("--markers", action="store_true", help="one chunked pass over X")
    p.add_argument("--out", default="confidence_report.md")
    args = p.parse_args()

    import anndata as ad
    path = Path(args.path)
    a = ad.read_h5ad(path, backed="r")
    obs = a.obs.copy()
    a.file.close()                       # obs is in memory; X stays on disk

    cols = list(obs.columns)
    if args.levels:
        ordered = [c for c in args.levels if c in cols]
    else:
        cand = pick(cols, level_pat, numeric=False, obs=obs)
        # keep plausible label columns: many-but-not-unique levels
        cand = [c for c in cand if 1 < obs[c].astype("category").cat.categories.size
                <= max(500, obs.shape[0] // 100)]
        def rank(c):
            m = re.search(r"(l|lvl|level)[ _-]?([123])", str(c), re.I)
            return int(m.group(2)) if m else (1 if re.search(r"broad|coarse", str(c), re.I)
                                              else 9)
        ordered = sorted(cand, key=lambda c: (rank(c),
                                              obs[c].astype("category").cat.categories.size))
    clusters = [args.cluster] if args.cluster else pick(cols, cluster_pat, numeric=False, obs=obs)
    flags = pick(cols, lowqual_pat, obs=obs)
    scores = pick(cols, score_pat, numeric=True, obs=obs)

    with open(args.out, "w") as fh:
        md(fh, f"# Annotation confidence — `{path.name}`\n")
        md(fh, f"`{a.n_obs:,} cells x {a.n_vars:,} genes`, {path.stat().st_size/1e9:.2f} GB\n")
        md(fh, "The donation was described as PRELIMINARY by its owner. This report is "
               "the measurement, not the description.\n")
        md(fh, f"- level columns used (coarse→fine): {', '.join(f'`{c}`' for c in ordered) or 'NONE FOUND'}")
        md(fh, f"- cluster column(s): {', '.join(f'`{c}`' for c in clusters) or 'none'}")
        md(fh, f"- flag column(s): {', '.join(f'`{c}`' for c in flags) or 'none'}")
        md(fh, f"- numeric score column(s): {len(scores)}\n")
        if not ordered:
            md(fh, "**No label column auto-detected — rerun with `--levels A B C`.**")
            return

        unassigned_share(obs, ordered, fh)
        qc_flag(obs, flags, ordered, fh)
        hierarchy(obs, ordered, fh)
        resolution_depth(obs, ordered, fh)
        cluster_purity(obs, clusters, ordered, fh)
        score_consistency(obs, scores, ordered, fh)
        if args.knn:
            knn_purity(path, obs, ordered, fh, args.knn_cells, args.k)
        if args.markers:
            marker_support(path, obs, ordered, fh)
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
