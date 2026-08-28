"""Profile the CellTypist label set and find out which of OUR cells it covers.

am74 produced CellTypist calls from every organ atlas over a 40M-cell merge of the 110M
corpus, as chunked h5ad plus one `*_labels.csv` per chunk keyed on cell_id.

If those cell_ids overlap our sections, this is a corpus-wide cross-reference that covers
tissues nobody has annotated - CTCL, pediatric ovary, whole embryo - and the per-owner
chase stops being the critical path. So the useful question is not what labels exist but
WHICH OF OUR CELLS CARRY ONE.

Streams the csvs; nothing is loaded whole.

  python profile_celltypist.py --dir <dir> --tissues renal_cell_carcinoma,lung
"""
import argparse
import collections
import csv
import sys
from pathlib import Path

import pandas as pd

import tls_common as tc
from q1_separability import corpus_cell_ids

csv.field_size_limit(1 << 24)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--dir", required=True)
    p.add_argument("--tissues", default="",
                   help="comma-separated; check cell-id overlap for these")
    p.add_argument("--max-sections", type=int, default=3,
                   help="sections per tissue to test the overlap on")
    p.add_argument("--max-rows", type=int, default=3_000_000,
                   help="rows to stream per csv when profiling labels (0 = all)")
    p.add_argument("--label-files", type=int, default=2, help="how many csvs to profile")
    args = p.parse_args()

    d = Path(args.dir)
    h5s = sorted(d.glob("*.h5ad"))
    csvs = sorted(d.glob("*_labels.csv"))
    print(f"{d}\n  {len(h5s)} h5ad chunks, {len(csvs)} label csvs")
    if h5s:
        tot = sum(f.stat().st_size for f in h5s) / 1e9
        print(f"  h5ad total {tot:.1f} GB, e.g. {h5s[0].name}")
    if not csvs:
        raise SystemExit("no *_labels.csv found -- check the directory")
    print(f"  e.g. {csvs[0].name}\n")

    # ---- what the label files contain
    label_cols, ids_seen = None, set()
    for f in csvs[:args.label_files]:
        with open(f, newline="") as fh:
            rdr = csv.reader(fh)
            hdr = next(rdr)
            if label_cols is None:
                label_cols = hdr
                print(f"{len(hdr)} columns in {f.name}:")
                for i, c in enumerate(hdr):
                    print(f"  [{i}] {c}")
                print()
            counts = {i: collections.Counter() for i in range(1, min(len(hdr), 12))}
            n = 0
            for row in rdr:
                n += 1
                if len(ids_seen) < 400_000:
                    ids_seen.add(row[0])
                for i in counts:
                    if i < len(row):
                        counts[i][row[i]] += 1
                if args.max_rows and n >= args.max_rows:
                    break
        print(f"{f.name}: {n:,} rows read")
        for i, c in counts.items():
            top = ", ".join(f"{k[:26]}={v:,}" for k, v in c.most_common(4))
            print(f"   [{i}] {hdr[i][:30]:32s} {len(c):5d} levels   {top}")
        print()

    print(f"collected {len(ids_seen):,} example cell ids, e.g. {list(ids_seen)[:3]}\n")

    # ---- do those ids look like ours?
    if not args.tissues:
        print("pass --tissues to test the overlap against our sections")
        return
    corpus = tc.load_corpus()
    for t in [x.strip() for x in args.tissues.split(",") if x.strip()]:
        sub = corpus[corpus.tissue == t].head(args.max_sections)
        if sub.empty:
            print(f"{t}: not in corpus_sections.csv")
            continue
        for r in sub.itertuples():
            sp = getattr(r, "spatial_h5", None)
            if not isinstance(sp, str):
                print(f"  {r.sample_name}: no spatial_h5 path")
                continue
            ours = set(map(str, corpus_cell_ids(sp)))
            hit = len(ours & ids_seen)
            print(f"  {r.sample_name:30s} {len(ours):8,d} cells   "
                  f"{hit:7,d} of our ids seen in the sample of theirs")
            if hit == 0:
                print(f"      ours look like {list(ours)[:2]}")
    print("\nZero overlap does not settle it -- only a sample of their ids was held. If the "
          "FORMAT of the two id styles differs, that is the real answer, and a join needs "
          "a shared key (section + cell index) rather than the raw id.")


if __name__ == "__main__":
    main()
