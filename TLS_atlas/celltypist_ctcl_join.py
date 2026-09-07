"""Can CellTypist calls be joined to CTCL cells, and on what key? Answer before annotating.

WHAT THE SHARDS ACTUALLY KEY ON. Their `cell_id` (`1002_batch68_0`) is constructed and joins
to nothing. But `source_id` carries the ORIGINAL FILE NAME,

    DG10-SKI-0-FFPE-1-s3-H1__filt_cells_filt_genes_raw_log1pnorm_counts.h5ad__<hash>

whose leading token is our own `sample_id`. So the section-level join is by name and is safe.
The per-cell key is `cell`, an INTEGER that runs 0..n-1 within each `source_id`, i.e. a ROW
INDEX in the original per-section file. A row index only joins positionally, and positional
joins are safe only if both sides hold the same rows in the same order.

THE TEST THAT DECIDES IT: compare cell counts per section. Our CTCL object holds 3,789,030
cells over 78 sections; CellTypist's entire `skin` tissue is 2,266,732 and covers our
AD/psoriasis skin as well. If any shared section has different counts on the two sides, at
least one was filtered and the row indices no longer correspond - in which case a positional
join would silently pair the wrong cells, which is worse than no join.

This script does not annotate. It reports whether annotating is possible.

  python celltypist_ctcl_join.py --out celltypist/ctcl_join
"""
import argparse
import re
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

import celltypist_config as cfg
from celltypist_by_tissue import obs_col


def section_of(source_id: str) -> str:
    """Our sample_id from a source_id: everything before the first '__'."""
    return str(source_id).split("__", 1)[0]


def shard_sections(path):
    """(section, n_cells, min_cell_index, max_cell_index, n_distinct_cell) per source_id."""
    with h5py.File(path, "r") as f:
        g = f["obs"]
        src = obs_col(g, "source_id")
        tis = obs_col(g, "tissue")
        cell = obs_col(g, "cell")
        if src is None:
            return pd.DataFrame()
    df = pd.DataFrame({"source_id": pd.Series(src).astype(str),
                       "tissue": pd.Series(tis).astype(str) if tis is not None else "?",
                       "cell": pd.to_numeric(pd.Series(cell), errors="coerce")})
    df["section"] = df["source_id"].map(section_of)
    out = df.groupby(["section", "tissue"], observed=True).agg(
        ct_cells=("cell", "size"),
        cell_min=("cell", "min"),
        cell_max=("cell", "max"),
        cell_nunique=("cell", "nunique"),
    ).reset_index()
    out["shard"] = Path(path).name
    return out


def ctcl_sections(path):
    with h5py.File(path, "r") as f:
        g = f["obs"]
        sid = obs_col(g, cfg.CTCL_SAMPLE_COL)
    s = pd.Series(sid).astype(str).value_counts()
    return s.rename_axis("section").reset_index(name="ctcl_cells")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--ct-dir", default=cfg.CT_DIR)
    p.add_argument("--ctcl", default=cfg.CTCL_H5AD)
    p.add_argument("--out", default=None)
    a = p.parse_args()

    shards = [s for s in sorted(Path(a.ct_dir).glob("shard_*.h5ad"))
              if not s.name.endswith("_annotated.h5ad")]

    parts = []
    for s in shards:
        try:
            d = shard_sections(s)
        except Exception as e:
            print(f"!! {s.name}: {e}")
            continue
        if len(d):
            parts.append(d)
    ct = pd.concat(parts, ignore_index=True)
    print(f"{len(ct):,} (section, tissue) pairs across {ct.shard.nunique()} shards\n")

    ours = ctcl_sections(a.ctcl)
    print(f"CTCL object: {len(ours)} sections, {ours.ctcl_cells.sum():,} cells")

    m = ours.merge(ct, on="section", how="left", indicator=True)
    found = m[m._merge == "both"].copy()
    missing = m[m._merge == "left_only"]

    print(f"\n{len(found)} of {len(ours)} CTCL sections found in the CellTypist shards.")
    if len(missing):
        print(f"{len(missing)} NOT found, e.g. {list(missing.section[:5])}")

    # ALWAYS write the tables, including on a zero-overlap run: a failed join is a finding and
    # the section lists are what diagnose it. Exiting before the write is what made the first
    # run useless (job 492876).
    if a.out:
        Path(a.out).parent.mkdir(parents=True, exist_ok=True)
        ct.to_csv(f"{a.out}_all_shard_sections.csv", index=False)
        ours.to_csv(f"{a.out}_ctcl_sections.csv", index=False)

    if not len(found):
        # Exact matching failed. Say WHY rather than just failing: show the shard sections
        # that look most like ours, so a case or suffix difference is visible immediately.
        # The project already hit this once - commit c89b8ab took CTCL from 27 to 58 of 78 by
        # matching case-insensitively - so a naive exact match was the wrong tool here.
        print("\nNo exact match. Nearest shard sections, for comparison:")
        ours_pref = {s.split("-")[0].upper() for s in ours.section}
        cand = ct[ct.section.str.upper().str.split("-").str[0].isin(ours_pref)]
        print(f"  shard sections sharing a donor prefix with ours: {len(cand)}")
        print(cand[["section", "tissue", "shard", "ct_cells"]].head(20).to_string(index=False))
        low = {s.lower(): s for s in ct.section}
        ci = [(s, low[s.lower()]) for s in ours.section if s.lower() in low]
        print(f"\n  case-insensitive matches: {len(ci)}  e.g. {ci[:5]}")
        skin_secs = sorted(ct[ct.tissue == "skin"].section.unique())
        print(f"\n  all {len(skin_secs)} shard sections with tissue=skin:")
        print("   " + "\n   ".join(skin_secs[:40]))
        raise SystemExit("No exact overlap. Tables were still written; read them before "
                         "concluding CellTypist has no CTCL cells.")

    print(f"tissue values on the CellTypist side: {sorted(found.tissue.unique())}")

    found["delta"] = found.ct_cells - found.ctcl_cells
    found["same_n"] = found.delta == 0
    # A row index that is 0..n-1 with no gaps is a positional key; anything else is not.
    found["contiguous"] = ((found.cell_min == 0)
                           & (found.cell_max == found.ct_cells - 1)
                           & (found.cell_nunique == found.ct_cells))

    print(f"\nsections where counts MATCH exactly: {int(found.same_n.sum())} / {len(found)}")
    print(f"sections where `cell` is a contiguous 0..n-1 index: "
          f"{int(found.contiguous.sum())} / {len(found)}")

    cols = ["section", "shard", "tissue", "ctcl_cells", "ct_cells", "delta", "contiguous"]
    print("\nfirst 15 shared sections:")
    print(found[cols].head(15).to_string(index=False))

    joinable = bool(found.same_n.all() and found.contiguous.all())
    print("\n" + "=" * 70)
    if joinable:
        print("POSITIONAL JOIN IS SAFE for these sections: every shared section has identical\n"
              "counts on both sides and a contiguous row index. Join on (section, cell) where\n"
              "`cell` indexes our object's rows within that section, in file order.")
    else:
        n_ok = int((found.same_n & found.contiguous).sum())
        print(f"POSITIONAL JOIN IS NOT SAFE for all sections. {n_ok} of {len(found)} qualify.\n"
              "For the rest the two sides hold different rows, so a row index pairs the WRONG\n"
              "cells. Restrict the comparison to the qualifying sections, or obtain the\n"
              "original per-section id from am74. Do NOT join the remainder positionally.")
    print("=" * 70)

    if a.out:
        Path(a.out).parent.mkdir(parents=True, exist_ok=True)
        found.to_csv(f"{a.out}_sections.csv", index=False)
        ct.to_csv(f"{a.out}_all_shard_sections.csv", index=False)
        print(f"\nwrote {a.out}_sections.csv")


if __name__ == "__main__":
    main()
