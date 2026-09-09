"""Naive all-model consensus computed on OUR OWN cells, with no join.

celltypist_naive.py reads am74's predictions and bridges to our cells by expression
fingerprint. That bridge is only needed because his predictions are on his cells. When we run
the models ourselves the annotation is already in our row order, so this script does the same
consensus arithmetic with the join step deleted.

Written for CTCL, which am74 never ran: 0 of 3,124,832 fingerprints matched his shards, so its
naive annotation cannot be obtained any other way.

Output matches celltypist_naive.py's schema exactly (row + the celltypist_allmodels_* columns)
so everything downstream is unchanged.
"""
from __future__ import annotations
import argparse, csv, os, re, sys
import numpy as np, pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cohort")
    ap.add_argument("--in-dir", default="/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/celltypist_allmodels")
    ap.add_argument("--onto", default="/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/docs/CELLTYPIST_ONTOLOGY.tsv")
    ap.add_argument("--out", default="/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/naive")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    df = pd.read_parquet(os.path.join(a.in_dir, f"{a.cohort}.parquet"))
    models = [re.sub(r"\.pkl$", "", c[:-7]) for c in df.columns if c.endswith("__label")]
    cols = {re.sub(r"\.pkl$", "", c[:-7]): c[:-7] for c in df.columns if c.endswith("__label")}
    print(f"{a.cohort}: {len(df):,} cells, {len(models)} models", flush=True)

    lab2broad = {}
    for r in csv.DictReader(open(a.onto), delimiter="\t"):
        lab2broad[(r["model"], r["label"])] = r["broad"]

    B = pd.DataFrame(index=df.index)
    for m in models:
        s = df[f"{cols[m]}__label"].astype(str)
        u = pd.Index(s.unique())
        B[m] = s.map({x: lab2broad.get((m, x), "other") for x in u})
    B = B.where(~B.isin(["other", "unknown", "ambiguous"]))

    cats = sorted({c for c in pd.unique(B.values.ravel()) if isinstance(c, str)})
    cnt = np.stack([(B == c).sum(axis=1).to_numpy() for c in cats], axis=1).astype(float)
    nvote = B.notna().sum(axis=1).to_numpy()
    best = cnt.argmax(axis=1)
    nbest = cnt[np.arange(len(df)), best]
    frac = np.divide(nbest, np.where(nvote == 0, 1, nvote))
    tot = cnt.sum(axis=1, keepdims=True)
    p = np.divide(cnt, np.where(tot == 0, 1, tot))
    with np.errstate(divide="ignore", invalid="ignore"):
        ent = -(p * np.where(p > 0, np.log2(p), 0.0)).sum(axis=1)
    second = np.sort(cnt, axis=1)[:, -2] if cnt.shape[1] > 1 else np.zeros(len(df))

    out = pd.DataFrame({
        "row": np.arange(len(df), dtype=np.int64),
        "celltypist_allmodels_broad": np.where(nvote > 0,
                                               np.array(cats, dtype=object)[best], "unknown"),
        "celltypist_allmodels_n_models": nvote,
        "celltypist_allmodels_vote_fraction": frac,
        "celltypist_allmodels_entropy": ent,
        "celltypist_allmodels_runnerup_votes": second,
    })
    path = os.path.join(a.out, f"{a.cohort}.parquet")
    out.to_parquet(path, index=False)
    print(f"wrote {path}  {len(out):,} rows  (no join: our own cells, row order preserved)")
    vc = out["celltypist_allmodels_broad"].value_counts()
    print("  naive consensus:", " | ".join(f"{k} {v:,}" for k, v in vc.head(10).items()))
    print(f"  median vote fraction {np.median(frac):.3f}  median entropy {np.median(ent):.3f}")


if __name__ == "__main__":
    main()
