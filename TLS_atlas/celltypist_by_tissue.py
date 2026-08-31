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
    """One obs column as strings, whichever way anndata stored the categorical.

    Two layouts exist and this file uses BOTH: `tissue` is a plain string array, while
    `celltypist_label` is old-style - integer codes in obs/<name> with the strings in
    obs/__categories/<name>. Reading the codes and stopping gives you 406 and 188 instead
    of cell type names, which is exactly the bug this replaces.
    """
    if name not in g:
        return None
    n = g[name]

    if isinstance(n, h5py.Group):                      # new style: categories + codes
        if "categories" in n and "codes" in n:
            cats = np.array([c.decode() if isinstance(c, bytes) else str(c)
                             for c in n["categories"][:]])
            codes = np.asarray(n["codes"][:])
            return np.where((codes >= 0) & (codes < len(cats)),
                            cats[np.clip(codes, 0, len(cats) - 1)], "")
        return None

    arr = np.asarray(n[:])

    # old style: codes here, strings in a sibling __categories group
    cats = None
    if "__categories" in g and name in g["__categories"]:
        cats = np.array([c.decode() if isinstance(c, bytes) else str(c)
                         for c in g["__categories"][name][:]])
    elif "categories" in n.attrs:                      # or an object reference in attrs
        try:
            ref = n.attrs["categories"]
            cats = np.array([c.decode() if isinstance(c, bytes) else str(c)
                             for c in g.file[ref][:]])
        except Exception:
            cats = None
    if cats is not None and np.issubdtype(arr.dtype, np.integer):
        return np.where((arr >= 0) & (arr < len(cats)),
                        cats[np.clip(arr, 0, len(cats) - 1)], "")

    if arr.dtype.kind in "SO":
        return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in arr])
    return arr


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
            if f is files[0] and lab is not None:
                ex = [str(x) for x in pd.unique(pd.Series(lab))[:6]]
                print(f"  `{args.label_col}` example values: {ex}")
                if all(e.strip().lstrip("-").isdigit() for e in ex if e.strip()):
                    raise SystemExit(
                        f"`{args.label_col}` is coming back as INTEGERS ({ex}). Those are "
                        f"category codes, not labels - the strings live elsewhere in the "
                        f"file. Fix the reader rather than reporting cluster ids as cell "
                        f"types.")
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
