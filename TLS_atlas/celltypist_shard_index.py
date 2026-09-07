"""Which shard holds which tissue, and can CTCL cells be joined to our sections?

BLOCKING QUESTION, ASKED BEFORE ANY ANNOTATION IS BUILT. `DATA_SUMMARY.md` records CellTypist
coverage for CTCL as `-`, and notes that CellTypist's single `skin` tissue value spans both
our skin (1.17M cells) and our CTCL (2.93M), which cannot be separated by tissue name. If that
is still true, a CTCL-versus-CellTypist comparison has no cells to compare and the rest of the
workflow is unbuildable. So this runs first and answers three things:

  1. WHICH TISSUES each of the 19 shards holds, from `obs/tissue`.
  2. WHAT THE IDS LOOK LIKE. Our CTCL manual annotation is keyed on the PAIR
     (`sample_id`, `cell_id`) - `AX10-SKI-0-FFPE-1-S7` and `aaaaabnf-1` - because `cell_id`
     alone repeats 1,856 times across sections (D35). The shards carry `cell`, `cell_id`,
     `source_id`, `donor_id` and `dataset_batch`. Whether any of those reproduces our
     `sample_id` decides whether the join is possible at all.
  3. WHETHER OUR CTCL cell_ids ACTUALLY APPEAR, tested by intersecting a sample of ids
     rather than by trusting a naming convention.

Reads obs metadata columns only, never X, so a 64 GB shard costs a few hundred MB.

  python celltypist_shard_index.py --out celltypist/shard_index
"""
import argparse
import collections
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

from celltypist_by_tissue import obs_col          # handles both categorical layouts

CT_DIR = ("/lustre/scratch126/cellgen/lotfollahi/am74/"
          "merged_expression_from_corpus110m_commongenes")
CTCL_H5AD = ("/lustre/scratch126/cellgen/lotfollahi/ss69/"
             "mf_xe_v2_20260825_3d675be33d.h5ad")

ID_COLS = ("cell", "cell_id", "source_id", "donor_id", "dataset_batch", "batch",
           "dataset", "assay", "tissue")


def shard_obs_summary(path, sample_n=5):
    """Value counts for the metadata columns, plus example ids. obs only."""
    out = {"shard": Path(path).name}
    with h5py.File(path, "r") as f:
        g = f["obs"]
        idx_key = g.attrs.get("_index", "_index")
        idx_key = idx_key.decode() if isinstance(idx_key, bytes) else str(idx_key)
        if idx_key in g:
            v = g[idx_key][:sample_n]
            out["index_examples"] = [x.decode() if isinstance(x, bytes) else str(x) for x in v]
        out["n_obs"] = int(g[idx_key].shape[0]) if idx_key in g else -1

        for c in ID_COLS:
            vals = obs_col(g, c)
            if vals is None:
                continue
            u = pd.Series(vals).value_counts()
            out[f"{c}__n_unique"] = int(len(u))
            out[f"{c}__top"] = " | ".join(f"{k}:{v:,}" for k, v in u.head(4).items())
            out[f"{c}__examples"] = list(u.index[:sample_n])
    return out


def ctcl_keys(path, sample_n=200_000):
    """Our CTCL (sample_id, cell_id) pairs, for testing whether the shards contain them."""
    with h5py.File(path, "r") as f:
        g = f["obs"]
        cid = obs_col(g, "cell_id")
        sid = obs_col(g, "sample_id")
    return cid, sid


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--ct-dir", default=CT_DIR)
    p.add_argument("--ctcl", default=CTCL_H5AD)
    p.add_argument("--out", default=None)
    a = p.parse_args()

    shards = sorted(Path(a.ct_dir).glob("shard_*.h5ad"))
    shards = [s for s in shards if not s.name.endswith("_annotated.h5ad")]
    print(f"{len(shards)} input shards in {a.ct_dir}\n")

    rows = []
    tissue_total = collections.Counter()
    for s in shards:
        try:
            r = shard_obs_summary(s)
        except Exception as e:
            print(f"!! {s.name}: {e}")
            continue
        rows.append(r)
        print(f"{s.name}  {r.get('n_obs', -1):>10,} cells")
        print(f"   index e.g. {r.get('index_examples')}")
        for c in ID_COLS:
            if f"{c}__n_unique" in r:
                print(f"   {c:<15} {r[f'{c}__n_unique']:>7,} unique   {r[f'{c}__top']}")
        print()

    df = pd.DataFrame(rows)

    # Does any shard actually contain our CTCL cells? Test by id intersection, not by name.
    print("=" * 70)
    print("Do our CTCL cell ids appear in the shards?")
    cid, sid = ctcl_keys(a.ctcl)
    if cid is None:
        print("  !! CTCL h5ad has no cell_id column; cannot test.")
    else:
        ours = set(pd.Series(cid).astype(str).unique())
        print(f"  CTCL object: {len(cid):,} cells, {len(ours):,} distinct cell_id")
        print(f"  CTCL sample_id examples: {list(pd.Series(sid).unique()[:3])}")
        for s in shards:
            with h5py.File(s, "r") as f:
                theirs_cid = obs_col(f["obs"], "cell_id")
            if theirs_cid is None:
                continue
            t = set(pd.Series(theirs_cid).astype(str).unique())
            inter = ours & t
            if inter:
                print(f"  {s.name}: {len(inter):,} shared cell_id values "
                      f"({len(inter)/len(ours):.1%} of ours)  e.g. {list(inter)[:3]}")

    if a.out:
        Path(a.out).parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(f"{a.out}.csv", index=False)
        print(f"\nwrote {a.out}.csv")


if __name__ == "__main__":
    main()
