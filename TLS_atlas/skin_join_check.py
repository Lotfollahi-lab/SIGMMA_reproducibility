"""Which obs column of the skin object joins to our section names?

The `Sample ID` column does not: ours read BK22-SKI-27-FO-1-S10-A1, theirs
BK39-SKI-27-FO-5 and, for a large block of cells, the literal string 'psoriasis'. This
scores every plausible column against our section list so the join is chosen on evidence
rather than on the column with the most promising name.

  python skin_join_check.py --obj <skin.h5ad> --tissue skin
"""
import argparse

import numpy as np
import pandas as pd

import tls_common as tc
from q1_separability import h5_obs

CANDIDATES = ["Sample ID", "sample_id", "sample", "DonorID", "xenium_id",
              "xenium_id_recoded", "info_id", "info_id2", "batch", "Xenium_ID"]


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--obj", required=True)
    p.add_argument("--tissue", default="skin")
    p.add_argument("--cols", help="comma-separated override")
    args = p.parse_args()

    ours = sorted({f.stem for f in tc.resolve_glob("detections", "*.parquet")})
    corpus = tc.load_corpus()
    named = set(corpus.loc[corpus.tissue == args.tissue, "sample_name"])
    if not named:                       # tissue absent from the manifest, use name token
        named = {s for s in ours if len(s.split("-")) > 1
                 and s.split("-")[1].upper() == "SKI"}
    named = sorted(named)
    print(f"{len(named)} of our sections to match, e.g. {named[:3]}\n")

    cols = [c.strip() for c in args.cols.split(",")] if args.cols else CANDIDATES
    for c in cols:
        v = h5_obs(args.obj, c)
        if v is None:
            print(f"{c:22s} -- not in obs")
            continue
        vals = pd.Series(v).astype(str)
        uniq = sorted(vals.unique())
        exact = len(set(uniq) & set(named))
        # prefix either way: theirs may drop our slide/region suffix, or carry a wrapper
        pref = sum(any(u == n or n.startswith(u + "-") or u.startswith(n + "-") or n in u
                       for u in uniq) for n in named)
        print(f"{c:22s} {len(uniq):4d} unique   exact {exact:3d}   "
              f"prefix/contains {pref:3d}   e.g. {uniq[:2]}")

    print("\nRead the prefix column: an exact match of 0 with a high prefix count means "
          "their names are ours with a suffix trimmed, and the join needs normalising "
          "rather than a different column.")


if __name__ == "__main__":
    main()
