"""Profile Duy Pham's lung PA annotation without loading it.

The file is 4.4 GB of CSV, so it is streamed a line at a time: columns, row count, the
value counts of the annotation column, and the sample ids. The last of those is the point.

The question that decides whether this dataset is usable at all: are its samples the same
sections that are already in our `lung` bank? If yes we have SIGMMA embeddings for them and
the blocked raw-data folder does not matter. If no, there are no embeddings, and lung can
only ever join the cell-level work.

  python profile_lung_csv.py --csv <path> --tissue lung
"""
import argparse
import collections
import csv
import sys

import h5py

import tls_common as tc

csv.field_size_limit(1 << 24)


def bank_sections(tissue):
    f = tc.bank_dir / f"{tissue}.h5"
    if not f.exists():
        return None
    with h5py.File(f, "r") as h:
        return sorted({v.decode() if isinstance(v, bytes) else str(v)
                       for v in h["section_id"][:]})


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--csv", required=True)
    p.add_argument("--tissue", default="lung")
    p.add_argument("--label-col", default="cellassign_pred_max")
    p.add_argument("--max-rows", type=int, default=0, help="0 = stream the whole file")
    args = p.parse_args()

    with open(args.csv, newline="") as fh:
        rdr = csv.reader(fh)
        header = next(rdr)
        print(f"{len(header)} columns:")
        for i, c in enumerate(header):
            print(f"  [{i}] {c}")

        low = [c.lower() for c in header]
        li = low.index(args.label_col.lower()) if args.label_col.lower() in low else None
        cands = [i for i, c in enumerate(low)
                 if any(k in c for k in ("sample", "section", "slide", "library", "fov",
                                         "run", "donor", "patient"))]
        print(f"\nlabel column `{args.label_col}` at index {li}")
        print(f"id-like columns: {[(i, header[i]) for i in cands]}\n")

        lab = collections.Counter()
        ids = {i: collections.Counter() for i in cands}
        n = 0
        for row in rdr:
            n += 1
            if li is not None and li < len(row):
                lab[row[li]] += 1
            for i in cands:
                if i < len(row):
                    ids[i][row[i]] += 1
            if args.max_rows and n >= args.max_rows:
                break
            if n % 2_000_000 == 0:
                print(f"  ... {n:,} rows", flush=True)

    print(f"\n{n:,} rows\n")
    if lab:
        print(f"`{args.label_col}` - {len(lab)} levels:")
        for k, v in lab.most_common(40):
            print(f"  {k[:44]:46s} {v:9,d}  {100*v/n:5.2f}%")
        lym = sum(v for k, v in lab.items()
                  if any(t in k.lower() for t in ("b cell", "b-cell", "t cell", "t-cell",
                                                  "plasma", "lymph", "nk ")))
        print(f"\n  lymphoid-looking classes: {lym:,} cells ({100*lym/n:.2f}%)")

    bank = bank_sections(args.tissue)
    print(f"\nour `{args.tissue}` bank: "
          f"{len(bank) if bank is not None else 'NO BANK FILE'} sections")
    if bank:
        print(f"  e.g. {bank[:3]}")
    for i in cands:
        vals = ids[i]
        print(f"\ncolumn [{i}] {header[i]} - {len(vals)} unique, e.g. "
              f"{list(vals)[:3]}")
        if bank:
            exact = len(set(vals) & set(bank))
            part = sum(any(str(v) in b or b in str(v) for b in bank) for v in vals)
            print(f"    exact matches to the bank: {exact}   substring: {part}")

    print("\nIf no column matches the bank, these are NOT the sections we have embeddings "
          "for, and lung can only enter the cell-level work.")


if __name__ == "__main__":
    main()
