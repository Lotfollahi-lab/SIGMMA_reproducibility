"""Detect TLS in one section from the spatial-transcriptomics lymphoid signature.

Paper-fidelity method (atlas cluster_TLS.py) on measured Xenium counts (iSTAR
super-resolution imputation is skipped — it upsamples coarse Visium, unneeded at
Xenium single-cell resolution). HookNet's H&E TLS head does not transfer to Sanger
post-stain H&E (validated 2026-07), so detection is ST-only:
  score(lymphoid) per cell -> bin to a grid -> masked gaussian smooth ->
  KMeans(k) on per-grid-cell mean score -> keep top-n clusters -> 8-connectivity
  connected components -> drop components below min area -> one TLS per component.
Coords are in H&E pixels (obsm/spatial) = zarr / SIGMMA-bank grid. Runs in sigmma2.

--score picks the arithmetic (D19). Default `score_genes` is background-subtracted and is
what all detections to date used; `mean` is the atlas's plain average over the signature
(iSTAR marker_score.py). Changing it changes which regions are found, so re-detect the whole
corpus rather than mixing the two, and pass the same --score to grade_tls_section.py.
"""
import argparse

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import ndimage
from sklearn.cluster import KMeans

import tls_common as tc

mpp = 0.5


def detect(xy, score, grid_px, smooth, k, n_top, min_cells):
    gx = (xy[:, 0] // grid_px).astype(int)
    gy = (xy[:, 1] // grid_px).astype(int)
    ny, nx = gy.max() + 1, gx.max() + 1
    ssum = np.zeros((ny, nx)); cnt = np.zeros((ny, nx))
    np.add.at(ssum, (gy, gx), score); np.add.at(cnt, (gy, gx), 1)
    mask = cnt > 0
    img = np.divide(ssum, cnt, out=np.zeros_like(ssum), where=mask)
    if smooth > 0:
        num = ndimage.gaussian_filter(img * mask, smooth)
        den = ndimage.gaussian_filter(mask.astype(float), smooth)
        img = np.divide(num, den, out=img.copy(), where=den > 1e-6)
    km = KMeans(n_clusters=k, random_state=0, n_init=10).fit(img[mask].reshape(-1, 1))
    order = np.argsort(km.cluster_centers_.ravel())  # low -> high score
    top = set(order[-n_top:].tolist())
    lymph = np.zeros((ny, nx), bool)
    lymph[mask] = np.isin(km.labels_, list(top))
    lab, n = ndimage.label(lymph, structure=np.ones((3, 3), int))
    cell_comp = lab[gy, gx]  # component id per cell (0 = not lymphoid)
    return lab, cell_comp, n


def signature_score(X, names, genes, how, seed, n_bins=25, ctrl_size=50):
    """Per-cell signature score, three modes.

    mean               the atlas's plain average of the markers. No control at all.
    score_genes        Scanpy's default: markers minus an expression-matched control set.
                       Scanpy draws ctrl_size genes from EVERY abundance group holding a
                       marker, regardless of how many markers that group holds -- so the
                       control does not mirror the markers' abundance profile and the
                       subtraction is only approximately matched.
    score_genes_prop   same control genes, but each group's contribution to the control
                       mean is weighted by its share of the markers, so the match is exact
                       by construction. Non-standard: use it to test whether the quirk
                       matters (check_control_bins.py), not as the default.
    """
    idx = {g: i for i, g in enumerate(names)}

    def colmean(gs):
        return np.asarray(X[:, [idx[g] for g in gs]].mean(axis=1)).ravel()

    if how == "mean":
        return colmean(genes)

    if how == "score_genes":
        a = ad.AnnData(X); a.var_names = names
        sc.tl.score_genes(a, genes, score_name="s", random_state=seed,
                          n_bins=n_bins, ctrl_size=ctrl_size)
        return a.obs["s"].to_numpy()

    if how != "score_genes_prop":
        raise ValueError(f"unknown --score {how}")

    # scanpy's binning, then a marker-share-weighted control mean
    mu = pd.Series(np.asarray(X.mean(axis=0)).ravel(), index=names)
    n_items = max(int(round(len(names) / (n_bins - 1))), 1)
    cut = (mu.rank(method="min") // n_items).astype(int)
    rng = np.random.default_rng(seed)
    marker_set = set(genes)
    ctrl = 0.0
    for b in sorted(cut[genes].unique()):
        in_b = [g for g in genes if cut[g] == b]
        pool = cut.index[cut == b]
        take = rng.choice(pool, ctrl_size, replace=False) if len(pool) > ctrl_size else pool
        keep = [g for g in take if g not in marker_set]
        if keep:
            ctrl = ctrl + (len(in_b) / len(genes)) * colmean(keep)
    return colmean(genes) - ctrl


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--idx", type=int, required=True)
    p.add_argument("--signature", default="lymphoid", choices=["lymphoid", "tls"])
    p.add_argument("--score", default="score_genes",
                   choices=["score_genes", "mean", "score_genes_prop"],
                   help="scoring arithmetic; see D19. Default matches all runs to date")
    p.add_argument("--grid-px", type=int, default=32, help="grid bin in px (32 = 16um)")
    p.add_argument("--smooth", type=float, default=1.0)
    p.add_argument("--k", type=int, default=5)
    p.add_argument("--n-top", type=int, default=1)
    p.add_argument("--min-area-um2", type=float, default=10000.0, help="~100x100um")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--overwrite", action="store_true")
    args = p.parse_args()

    df = tc.load_corpus()
    row = df.iloc[args.idx - 1]
    section = row["sample_name"]
    out_pq = tc.out_root / "detections" / f"{section}.parquet"
    out_pq.parent.mkdir(parents=True, exist_ok=True)
    if out_pq.exists() and not args.overwrite:
        print(f"[{args.idx}] {section}: detections exist, skipping")
        return

    xy, names, X = tc.read_spatial(row["spatial_h5"])
    genes = [g for g in tc.load_tls_signature(args.signature) if g in set(names)]
    score = signature_score(X, names, genes, args.score, args.seed)

    min_cells = max(1, int(round(args.min_area_um2 / (args.grid_px * mpp) ** 2)))
    lab, cell_comp, n = detect(xy, score, args.grid_px, args.smooth, args.k,
                               args.n_top, min_cells)

    rows = []
    for comp in range(1, n + 1):
        ys, xs = np.where(lab == comp)
        if len(xs) < min_cells:
            continue
        members = cell_comp == comp
        x0, y0 = int(xs.min() * args.grid_px), int(ys.min() * args.grid_px)
        x1, y1 = int((xs.max() + 1) * args.grid_px), int((ys.max() + 1) * args.grid_px)
        rows.append({
            "tls_id": f"{section}:{comp}", "section": section,
            "tissue": row["tissue"], "disease": row["disease"],
            "patient_id": row.get("patient_id"),
            "x0": x0, "y0": y0, "x1": x1, "y1": y1,
            "cx": float(xy[members, 0].mean()), "cy": float(xy[members, 1].mean()),
            "area_px": float((x1 - x0) * (y1 - y0)),
            "n_cells": int(members.sum()),
            "tls_score": float(score[members].mean()),
        })

    out = pd.DataFrame(rows)
    out.to_parquet(out_pq, index=False)
    print(f"[{args.idx}] {section}: {len(out)} TLS ({len(genes)} {args.signature} genes, "
          f"score={args.score}) "
          f"-> {out_pq}", flush=True)


if __name__ == "__main__":
    main()
