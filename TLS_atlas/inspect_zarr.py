"""First look at an AnnData ZARR store: obs columns, label candidates, and one column's values.

inspect_annotations.py uses h5py and cannot read zarr. The layout is the same though: obs
is a group, and each column is either an array or a group holding `categories` + `codes`.
Only the columns asked for are read, so a multi-million-cell store costs almost nothing.

  python inspect_zarr.py --store <path.zarr>
  python inspect_zarr.py --store <path.zarr> --col disease --col cell_type
"""
import argparse
import re

import numpy as np
import pandas as pd
import zarr

LABEL_HINT = re.compile(r"(cell.?type|celltype|annot|label|lvl|level|L[123]|ident|"
                        r"leiden|cluster|predict|niche|state)", re.I)


def obs_col(g, name):
    """One obs column as a numpy array, categorical-aware."""
    n = g[name]
    if isinstance(n, zarr.hierarchy.Group):
        if "categories" in n and "codes" in n:
            cats = np.asarray(n["categories"][:]).astype(str)
            codes = np.asarray(n["codes"][:])
            out = np.where((codes >= 0) & (codes < len(cats)),
                           cats[np.clip(codes, 0, len(cats) - 1)], "")
            return out
        return None
    return np.asarray(n[:])


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--store", required=True)
    p.add_argument("--col", action="append", default=[],
                   help="print full value counts for this column (repeatable)")
    p.add_argument("--top", type=int, default=40)
    args = p.parse_args()

    z = zarr.open(args.store, mode="r")
    print(f"store: {args.store}")
    print(f"top-level keys: {sorted(z.keys())}\n")

    obs = z["obs"]
    cols = [k for k in obs.keys() if not k.startswith("_")]
    print(f"obs columns ({len(cols)}):")
    print("  " + ", ".join(sorted(cols)) + "\n")

    if "var" in z:
        v = z["var"]
        for k in ("gene_name", "_index", "gene_ids"):
            if k in v:
                names = np.asarray(v[k][:]).astype(str)
                print(f"var/{k}: {len(names):,} genes, e.g. {list(names[:8])}\n")
                break

    want = args.col or [c for c in cols if LABEL_HINT.search(c)]
    if not args.col:
        print(f"columns that look like labels ({len(want)}): {sorted(want)}\n")

    for c in want:
        try:
            v = obs_col(obs, c)
        except Exception as e:
            print(f"** {c}: unreadable ({e})\n")
            continue
        if v is None:
            print(f"** {c}: nested group, skipped\n")
            continue
        s = pd.Series(v.astype(str))
        vc = s.value_counts()
        print(f"** `{c}` - {len(vc)} levels, {len(s):,} cells")
        print(vc.head(args.top).to_string())
        if len(vc) > args.top:
            print(f"   ... {len(vc) - args.top} more levels")
        print()


if __name__ == "__main__":
    main()
