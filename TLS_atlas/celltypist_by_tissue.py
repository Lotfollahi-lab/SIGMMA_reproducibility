"""CellTypist labels per tissue, straight from the annotated shards' obs.

The `*_labels.csv` files are the wrong place to look: 49 models side by side under repeated
column names, keyed on a constructed id (`1002_batch4_0`) that joins to nothing. The
ANNOTATED h5ad carries what is actually needed - `tissue`, a consensus `celltypist_label`,
and `celltypist_agreement` - so no cell-id join is required.

Reads obs only, one column at a time, so a 2.6-64 GB shard costs a few hundred MB.

  python celltypist_by_tissue.py --dir <celltypist_results> --out results/celltypist
"""
import argparse
import collections
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

LYMPH = ("b cell", "b-cell", "plasma", "t cell", "t-cell", "cd4", "cd8", "treg", "tfh",
         "nk ", "nkt", "lymph", "germinal", "naive b", "memory b")


def obs_col(g, name):
    """One obs column, categorical-aware, as strings."""
    if name not in g:
        return None
    n = g[name]
    if isinstance(n, h5py.Group):
        if "categories" in n and "codes" in n:
            cats = np.array([c.decode() if isinstance(c, bytes) else str(c)
                             for c in n["categories"][:]])
            codes = n["codes"][:]
            out = np.where((codes >= 0) & (codes < len(cats)),
                           cats[np.clip(codes, 0, len(cats) - 1)], "")
            return out
        return None
    v = n[:]
    if v.dtype.kind in "SO":
        return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in v])
    return v


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--dir", required=True)
    p.add_argument("--tissue-col", default="tissue")
    p.add_argument("--label-col", default="celltypist_label")
    p.add_argument("--agree-col", default="celltypist_agreement")
    p.add_argument("--out", default="results/celltypist")
    args = p.parse_args()

    files = sorted(Path(args.dir).glob("*_annotated.h5ad"))
    print(f"{len(files)} annotated shards in {args.dir}\n")

    per_tissue = collections.Counter()
    labelled = collections.Counter()
    pairs = collections.Counter()
    agree = collections.defaultdict(list)
    other_ids = {}

    for f in files:
        with h5py.File(f, "r") as h:
            g = h["obs"]
            if f is files[0]:
                print(f"obs columns: {', '.join(sorted(g.keys()))}\n")
            tis = obs_col(g, args.tissue_col)
            lab = obs_col(g, args.label_col)
            if tis is None or lab is None:
                print(f"  {f.name}: missing {args.tissue_col} or {args.label_col} -- skipped")
                continue
            ag = obs_col(g, args.agree_col)
            for c in ("cell", "source_id", "donor_id", "dataset_batch"):
                if c in g and c not in other_ids:
                    v = obs_col(g, c)
                    if v is not None:
                        other_ids[c] = list(pd.unique(pd.Series(v))[:3])
            for t, l in zip(tis, lab):
                per_tissue[t] += 1
                if l and l.lower() not in ("nan", "none", "unassigned", ""):
                    labelled[t] += 1
                    pairs[(t, l)] += 1
            if ag is not None and np.issubdtype(np.asarray(ag).dtype, np.number):
                for t, a in zip(tis, ag):
                    agree[t].append(float(a))
        print(f"  {f.name:34s} {len(tis):9,d} cells", flush=True)

    T = pd.DataFrame({"cells": pd.Series(per_tissue),
                      "labelled": pd.Series(labelled)}).fillna(0).astype(int)
    T["pct_labelled"] = (100 * T.labelled / T.cells.replace(0, np.nan)).round(1)
    if agree:
        T["mean_agreement"] = pd.Series({t: float(np.mean(v)) for t, v in agree.items()}).round(3)

    lym = collections.Counter()
    for (t, l), n in pairs.items():
        if any(k in l.lower() for k in LYMPH):
            lym[t] += n
    T["lymphoid"] = pd.Series(lym).fillna(0).astype(int)
    T["pct_lymphoid"] = (100 * T.lymphoid / T.cells.replace(0, np.nan)).round(2)
    T = T.sort_values("cells", ascending=False)

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    T.to_csv(out.with_name(out.name + "_by_tissue.tsv"), sep="\t")
    P = (pd.Series(pairs).rename("cells").reset_index()
         .rename(columns={"level_0": "tissue", "level_1": "celltypist_label"})
         .sort_values(["tissue", "cells"], ascending=[True, False]))
    P.to_csv(out.with_name(out.name + "_tissue_x_label.tsv"), sep="\t", index=False)

    print(f"\n{int(T.cells.sum()):,} cells over {len(T)} tissue values\n")
    print(T.to_string())
    print("\nother id-ish columns, for joining to our sections:")
    for k, v in other_ids.items():
        print(f"  {k:16s} e.g. {v}")
    print(f"\nwrote {out.name}_by_tissue.tsv and {out.name}_tissue_x_label.tsv")


if __name__ == "__main__":
    main()
