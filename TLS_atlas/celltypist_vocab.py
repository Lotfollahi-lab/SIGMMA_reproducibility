"""The label vocabulary of all 49 CellTypist callers, per shard — step 1 of the vote.

SEPARATE TRACK. Nothing here touches the expert-annotation analysis; all outputs are prefixed
`celltypist_`.

WHY A VOTE NEEDS THIS FIRST. Each shard's `*_labels.csv` is 148 columns: `cell_id` plus 49
repeats of (`predicted_labels`, `over_clustering`, `majority_voting`). One cell's first three
callers read:

    Mid fibro | FIBROBLAST_X | SMG_Mucous

Those are not three disagreements about biology, they are three vocabularies. A mode taken over
the raw strings would therefore find agreement almost nowhere, which is exactly how am74's own
`majority_voting` came out degenerate (94.5% of one shard called 'Mid fibro'). Every caller has
to be mapped onto one shared category set before anything is counted, so the vote is over
*what the cell is* rather than over *how an atlas spells it*.

Two other things measured here that the annotated h5ad cannot give:

  - `celltypist_label` in `*_annotated.h5ad` is 526 categories of NUMERIC STRINGS ('0', '1',
    '2') with no name mapping in the file, so it is unusable directly.
  - `celltypist_agreement` there is the constant 0.3333 across all 261,495 cells of shard 4,
    so it carries no information. The agreement fraction has to be recomputed from these
    columns.

`predicted_labels` is used, not `majority_voting`: the latter is already collapsed over
`over_clustering` clusters and is where the degeneracy lives.

  python celltypist_vocab.py --dir <celltypist_results> --out celltypist/vocab
"""
import argparse
import collections
import csv
from pathlib import Path

import pandas as pd

_csv_limit = 1 << 24
csv.field_size_limit(_csv_limit)


def shard_vocab(path, chunk=500_000):
    """Per model-column label counts, streamed. Returns {col_index: Counter}."""
    head = pd.read_csv(path, nrows=0)
    cols = list(head.columns)
    pred = [i for i, c in enumerate(cols) if c.startswith("predicted_labels")]
    if not pred:
        raise SystemExit(f"{path}: no predicted_labels column; header starts {cols[:6]}")
    counts = {i: collections.Counter() for i in pred}
    n = 0
    for part in pd.read_csv(path, usecols=pred, dtype=str, chunksize=chunk,
                            names=cols, header=0, low_memory=False):
        n += len(part)
        for i, c in zip(pred, part.columns):
            counts[i].update(part[c].fillna("").astype(str))
    return counts, n, len(pred)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--shards", nargs="*", help="limit to these shard stems")
    ap.add_argument("--out", default="celltypist/vocab")
    a = ap.parse_args()

    import tls_common as tc
    files = sorted(Path(a.dir).glob("*_labels.csv"))
    if a.shards:
        files = [f for f in files if any(s in f.name for s in a.shards)]
    if not files:
        raise SystemExit(f"no *_labels.csv under {a.dir}")
    print(f"  {len(files)} shards")

    rows, per_model_rows, total = [], [], 0
    for f in files:
        counts, n, n_models = shard_vocab(f)
        total += n
        allc = collections.Counter()
        for i, c in counts.items():
            allc.update(c)
            per_model_rows.append(dict(shard=f.stem, model_col=i, n_labels=len(c),
                                       top=c.most_common(1)[0][0],
                                       top_frac=round(c.most_common(1)[0][1] / max(n, 1), 3)))
        print(f"    {f.stem}: {n:,} cells x {n_models} callers, "
              f"{len(allc):,} distinct labels pooled")
        for lab, k in allc.items():
            rows.append(dict(shard=f.stem, label=lab, calls=k))

    V = pd.DataFrame(rows)
    pooled = (V.groupby("label", as_index=False).calls.sum()
              .sort_values("calls", ascending=False))
    pooled["pct_of_calls"] = (100 * pooled.calls / pooled.calls.sum()).round(3)
    p1 = tc.out_path(f"{a.out}_labels.tsv")
    pooled.to_csv(p1, sep="\t", index=False)
    p2 = tc.out_path(f"{a.out}_per_model.tsv")
    pd.DataFrame(per_model_rows).to_csv(p2, sep="\t", index=False)

    print(f"\n  {total:,} cells, {len(pooled):,} distinct labels across all callers")
    print(f"  top 25 by call volume:")
    print(pooled.head(25).to_string(index=False))
    print(f"\n  wrote {p1}\n  wrote {p2}")
    print("  Next: map every one of these onto the 13 cross-organ categories, then vote.")


if __name__ == "__main__":
    main()
