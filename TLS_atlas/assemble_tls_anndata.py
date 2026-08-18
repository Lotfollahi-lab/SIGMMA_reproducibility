"""Assemble per-section TLS AnnData from the SIGMMA embedding bank.

For each detected/subtyped TLS, snaps its bbox to the 256px tile grid, fetches every
embedding (st_emb and image_emb at micro/meso/macro) for each constituent tile from the
bank, and builds two AnnData:
a tile-level object (one row per 256px tile) and a TLS-pooled object (mean over a
TLS's tiles). obs carries tls_id, tls_subtype, disease, tissue, section,
patient_id, tls_score. Runs in sigmma2. Bank-only: tiles absent from the bank are
reported and dropped.

All six representations land in .obsm (st_emb_{micro,meso,macro},
image_emb_{micro,meso,macro}); X holds the primary one (--scale, --modality) for
convenience. Fetching all six costs one pass over the same rows, and q2_maturity.py needs
them side by side: a TLS is 100-500 um against a 128 um tile, so which scale resolves
maturity is an open question, and the informative comparisons are cross-modal (image
embedding vs gene grade, ST embedding vs YOLO grade) because the same-modality ones are
partly self-confirming (D16/D21).
"""
import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

import tls_common as tc

SCALES = ["micro", "meso", "macro"]
MODALITIES = ["st_emb", "image_emb"]


def tls_score_per_cell(names, X):
    genes = [g for g in tc.load_tls_signature("tls") if g in set(names)]
    if not genes:
        return None
    idx = [names.index(g) for g in genes]
    sub = X[:, idx]
    return np.asarray(sub.mean(axis=1)).ravel()  # mean log1p over signature genes


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--idx", type=int, required=True)
    p.add_argument("--scale", default="macro", choices=SCALES,
                   help="which representation lands in X; all six go to .obsm regardless")
    p.add_argument("--modality", default="st_emb", choices=MODALITIES)
    p.add_argument("--overwrite", action="store_true")
    args = p.parse_args()

    df = tc.load_corpus()
    row = df.iloc[args.idx - 1]
    section, tissue = row["sample_name"], row["tissue"]
    tiles_out = tc.out_root / "anndata" / f"{section}_tiles.h5ad"
    pooled_out = tc.out_root / "anndata" / f"{section}_pooled.h5ad"
    tiles_out.parent.mkdir(parents=True, exist_ok=True)
    if tiles_out.exists() and pooled_out.exists() and not args.overwrite:
        print(f"[{args.idx}] {section}: anndata exist, skipping")
        return

    sub_pq = tc.resolve("subtypes", f"{section}.parquet")
    det_pq = tc.resolve("detections", f"{section}.parquet")
    src = sub_pq if sub_pq.exists() else det_pq
    tls = pd.read_parquet(src)
    if len(tls) == 0 or "x0" not in tls.columns:
        print(f"[{args.idx}] {section}: no TLS instances")
        for outp in (tiles_out, pooled_out):
            ad.AnnData(np.zeros((0, 512), np.float32)).write_h5ad(outp)
        return

    # per-cell TLS signature score for this section
    xy, names, X = tc.read_spatial(row["spatial_h5"])
    cell_score = tls_score_per_cell(names, X)

    keys = [f"{m}_{sc}" for m in MODALITIES for sc in SCALES]
    primary = f"{args.modality}_{args.scale}"
    bank = tc.Bank(tissue, args.scale)
    available = bank.keys()
    missing_keys = [k for k in keys if k not in available]
    if missing_keys:
        print(f"[{args.idx}] {section}: bank lacks {missing_keys} -- skipping those",
              flush=True)
        keys = [k for k in keys if k in available]
    if primary not in keys:
        raise SystemExit(f"[{args.idx}] {section}: primary key {primary} not in the bank "
                         f"({sorted(available)})")

    tile_rows = []
    tile_emb = {k: [] for k in keys}
    pooled_rows = []
    pooled_emb = {k: [] for k in keys}
    n_missing = 0
    for r in tls.itertuples():
        tiles = tc.snap_tiles(r.x0, r.y0, r.x1, r.y1)
        embs = {}
        found = None
        for k in keys:
            e, f = bank.fetch(section, tiles, key=k)
            embs[k] = e
            found = f if found is None else found  # same rows for every key
        n_missing += int((~found).sum())
        if found.sum() == 0:
            continue
        found_tiles = [t for t, f in zip(tiles, found) if f]
        if cell_score is not None:
            m = tc.tile_mask(xy, r.x0, r.y0, r.x1 - r.x0) & (xy[:, 1] >= r.y0) & (xy[:, 1] < r.y1)
            score = float(np.nanmean(cell_score[m])) if m.any() else np.nan
        else:
            score = np.nan
        base = {
            "tls_id": r.tls_id, "section": section, "tissue": tissue,
            "disease": r.disease, "patient_id": getattr(r, "patient_id", None),
            "tls_subtype": getattr(r, "tls_subtype", None),
            "tls_score": score,
            "area_px": getattr(r, "area_px", np.nan),
        }
        for i, (xs, ys) in enumerate(found_tiles):
            tile_rows.append({**base, "x_start": xs, "y_start": ys})
            for k in keys:
                tile_emb[k].append(embs[k][i])
        pooled_rows.append({**base, "n_tiles": int(found.sum())})
        for k in keys:
            pooled_emb[k].append(embs[k].mean(0))

    def build(rows, embs):
        if not rows:
            return ad.AnnData(np.zeros((0, 512), np.float32))
        a = ad.AnnData(np.vstack(embs[primary]).astype(np.float32),
                       obs=pd.DataFrame(rows))
        a.obs_names = (a.obs["tls_id"].astype(str) + ":" +
                       a.obs.groupby("tls_id").cumcount().astype(str)).values
        for k in keys:
            a.obsm[k] = np.vstack(embs[k]).astype(np.float32)
        a.uns["primary_key"] = primary
        return a

    build(tile_rows, tile_emb).write_h5ad(tiles_out)
    build(pooled_rows, pooled_emb).write_h5ad(pooled_out)
    print(f"[{args.idx}] {section}: {len(pooled_rows)} TLS, {len(tile_rows)} tiles, "
          f"{n_missing} tiles missing from bank, {len(keys)} representations "
          f"-> {tiles_out.name}", flush=True)


if __name__ == "__main__":
    main()
