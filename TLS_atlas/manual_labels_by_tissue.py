"""The label vocabulary of every MANUAL annotation we hold, per tissue.

The companion to celltypist_by_tissue.py. That one reads automated CellTypist calls from
am74's shards; this one reads the annotations people actually sent us, whatever shape they
arrived in:

  h5ad             one object with a label column        (ccRCC, skin)
  directory        one h5ad per section                  (glioblastoma)
  csv / tsv        streamed, a label column              (adrenocortical, lung)

Same --annot spec as slide_inventory.py:
  --annot tissue=path:section_col:label_col:cell_id_col      (section_col unused here)

Reports per tissue: total labelled cells, how many distinct labels, and how many fall in a
lymphoid class - the number that ruled skin and adrenocortical out as aggregate cohorts.
Writes the full tissue x label table, because the vocabularies differ so much between
annotators that only the raw list tells you what a tissue can support.

  python manual_labels_by_tissue.py --annot ... --annot ... --out results/manual_labels
"""
import argparse
import collections
import csv as _csv
from pathlib import Path

import h5py
import pandas as pd

from q1_separability import h5_obs

_csv.field_size_limit(1 << 24)

LYMPH = ("b cell", "b-cell", "bcell", "b lymph", "plasma", "t cell", "t-cell", "t lymph",
         "cd4", "cd8", "treg", "tfh", "trm", "nk ", "nk cell", "nkt", "lymphoid",
         "lymphocyte", "th1", "th2", "th17", "tcm", "tem", "naive t", "germinal")


def parse_annot(spec):
    tissue, rest = spec.split("=", 1)
    parts = rest.split(":")
    if len(parts) != 4:
        raise SystemExit(f"--annot needs path:section_col:label_col:cell_id_col, got {rest!r}")
    return tissue, dict(zip(["path", "section_col", "label_col", "cell_id_col"], parts))


def labels_from(cfg):
    """Counter of label -> cells, whatever container the annotation arrived in."""
    ap, col = Path(cfg["path"]), cfg["label_col"]
    c = collections.Counter()

    if ap.is_dir():
        files = [f for f in sorted(ap.glob("*.h5ad"))
                 if "_with_visium_niches" not in f.name]
        for f in files:
            v = h5_obs(f, col)
            if v is None:
                print(f"     !! {f.name}: no `{col}`")
                continue
            c.update(pd.Series(v).astype(str))
        return c, f"{len(files)} h5ad"

    if ap.suffix.lower() in (".csv", ".tsv"):
        delim = "\t" if ap.suffix.lower() == ".tsv" else ","
        with open(ap, newline="") as fh:
            rdr = _csv.reader(fh, delimiter=delim)
            hdr = next(rdr)
            low = [h.strip().lower() for h in hdr]
            if col.strip().lower() not in low:
                raise SystemExit(f"`{col}` not in {hdr[:10]}")
            i = low.index(col.strip().lower())
            for row in rdr:
                if i < len(row):
                    c[row[i].strip()] += 1
        return c, ap.name

    v = h5_obs(ap, col)
    if v is None:
        raise SystemExit(f"`{col}` not in the obs of {ap.name}")
    c.update(pd.Series(v).astype(str))
    return c, ap.name


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--annot", action="append", required=True)
    p.add_argument("--top", type=int, default=12, help="labels to print per tissue")
    p.add_argument("--out", default="results/manual_labels")
    args = p.parse_args()

    rows, summary = [], []
    for spec in args.annot:
        tissue, cfg = parse_annot(spec)
        print(f"\n=== {tissue}  [{cfg['label_col']}]")
        c, src = labels_from(cfg)
        c.pop("", None)
        for junk in ("nan", "None", "none", "NA", "unassigned", "Unassigned"):
            c.pop(junk, None)
        total = sum(c.values())
        lym = sum(n for k, n in c.items() if any(t in k.lower() for t in LYMPH))
        b = sum(n for k, n in c.items()
                if any(t in k.lower() for t in ("b cell", "b-cell", "bcell", "b lymph"))
                and "plasma" not in k.lower())
        pl = sum(n for k, n in c.items() if "plasma" in k.lower())
        print(f"  {total:,} labelled cells, {len(c)} distinct labels   [{src}]")
        print(f"  lymphoid {lym:,} ({100*lym/total:.2f}%)   B {b:,}   plasma {pl:,}")
        for k, n in c.most_common(args.top):
            print(f"    {k[:46]:48s} {n:9,d}  {100*n/total:5.2f}%")
        if len(c) > args.top:
            print(f"    ... {len(c) - args.top} more labels")
        summary.append({"tissue": tissue, "source": src, "label_col": cfg["label_col"],
                        "labelled_cells": total, "n_labels": len(c),
                        "lymphoid": lym, "pct_lymphoid": round(100 * lym / total, 2),
                        "B_cells": b, "plasma_cells": pl})
        rows += [{"tissue": tissue, "label": k, "cells": n} for k, n in c.items()]

    S = pd.DataFrame(summary).sort_values("labelled_cells", ascending=False)
    L = pd.DataFrame(rows).sort_values(["tissue", "cells"], ascending=[True, False])
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    S.to_csv(out.with_name(out.name + "_by_tissue.tsv"), sep="\t", index=False)
    L.to_csv(out.with_name(out.name + "_tissue_x_label.tsv"), sep="\t", index=False)
    print("\n" + S.to_string(index=False))
    print("\nA B-cell count near zero means that tissue cannot support aggregate work, "
          "whatever else it offers: skin and adrenocortical both fail on this.")
    print(f"\nwrote {out.name}_by_tissue.tsv and {out.name}_tissue_x_label.tsv")


if __name__ == "__main__":
    main()
