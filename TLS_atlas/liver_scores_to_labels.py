"""SUPERSEDED 2026-09-02 - do not use. Kept only so the reasoning is on the record.

Zichen's guidance: the "<type> score (shared|full)" columns were "just rough scanpy
score_genes gene programs that I used as a guide during cell type annotation". They are not
a calibrated per-cell-type score and must not be turned into labels. Use `L3_annot` instead
(see liver_l3_labels.py); ignore L1 and L2. And the "Low quality" cells genuinely are low
quality - leave them out rather than forcing an annotation onto them.

Original rationale below, which was wrong about the premise.

Liver has no usable L2/L3 labels, but it does have per-cell-type SCORES. Use those.

`L2_annot` and `L3_annot` read as "Low quality" for all 1.8M cells, so liver's B compartment
- the number that decides whether it joins lung and ccRCC as a usable tissue (D30) - is
unmeasured. But the object carries a score per cell for each broad type:

    Hepatocytes, Hepatic stellate cells, Cholangiocytes, Macrophages, T cells, B cells,
    LSECs, NK cells, Portal endothelial cells        each as "(shared)" and "(full)"

Assigning each cell to its highest-scoring type gives a provisional label. That is NOT a
trained classifier and this script does not pretend otherwise:

  - scores are not necessarily comparable BETWEEN types (different marker-set sizes), so a
    type with more markers can win by construction;
  - a cell whose scores are all low still gets assigned to something, so the margin between
    the top two scores is reported and a low-margin flag is counted;
  - "(shared)" is computed on genes common across panels and "(full)" on everything, so the
    two can disagree. Both are run and the disagreement is reported, because that is the
    honest measure of how much to trust either.

Read it as an estimate good enough to answer "is there a B compartment at all", not as an
annotation to build on.

  python liver_scores_to_labels.py --obj <liver.h5ad> --out results/liver_scores
"""
import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd

from q1_separability import h5_obs

SCORE = re.compile(r"^(.*?) score \((shared|full)\)$")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--obj", required=True)
    p.add_argument("--section-col", default="section")
    p.add_argument("--extra-cols", default="disease,patient_id,L1_annot")
    p.add_argument("--min-margin", type=float, default=0.05,
                   help="top minus second score below this counts as low confidence")
    p.add_argument("--out", default="results/liver_scores")
    args = p.parse_args()

    import h5py
    with h5py.File(args.obj, "r") as h:
        cols = list(h["obs"].keys())
    types = {}
    for c in cols:
        m = SCORE.match(c)
        if m:
            types.setdefault(m.group(2), []).append((m.group(1), c))
    if not types:
        raise SystemExit(f"no '<type> score (shared|full)' columns among {cols[:15]}")
    for k, v in types.items():
        print(f"{k}: {len(v)} score columns -> {[t for t, _ in v]}")

    sec = h5_obs(args.obj, args.section_col)
    if sec is None:
        raise SystemExit(f"no `{args.section_col}` in obs; columns are {cols[:20]}")
    sec = pd.Series(sec).astype(str)
    print(f"\n{len(sec):,} cells over {sec.nunique()} sections")

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    calls = {}

    for variant, pairs in sorted(types.items()):
        names = [t for t, _ in pairs]
        M = np.column_stack([np.asarray(h5_obs(args.obj, c), dtype=np.float32)
                             for _, c in pairs])
        order = np.argsort(-M, axis=1)
        top = order[:, 0]
        margin = M[np.arange(len(M)), order[:, 0]] - M[np.arange(len(M)), order[:, 1]]
        lab = pd.Series([names[i] for i in top], name=variant)
        calls[variant] = lab
        low = margin < args.min_margin

        print(f"\n=== {variant} ===")
        vc = lab.value_counts()
        for k, v in vc.items():
            print(f"  {k:34s} {v:9,d}  {100*v/len(lab):5.2f}%")
        b = int((lab == "B cells").sum()) if "B cells" in names else 0
        t = int((lab == "T cells").sum()) if "T cells" in names else 0
        print(f"  B cells {b:,} ({100*b/len(lab):.2f}%)   T cells {t:,} "
              f"({100*t/len(lab):.2f}%)")
        print(f"  low-confidence (margin < {args.min_margin}): {int(low.sum()):,} "
              f"({100*low.mean():.1f}%) - excluding them, B = "
              f"{int(((lab == 'B cells') & ~low).sum()):,}")

        per = (pd.DataFrame({"section": sec, "label": lab, "low": low})
               .groupby(["section", "label"]).size().rename("cells").reset_index())
        per.to_csv(out.with_name(f"{out.name}_{variant}_by_section.tsv"), sep="\t",
                   index=False)

    if len(calls) == 2:
        a, b = sorted(calls)
        agree = (calls[a] == calls[b])
        print(f"\n'{a}' and '{b}' agree on {100*agree.mean():.1f}% of cells")
        both_b = ((calls[a] == "B cells") & (calls[b] == "B cells")).sum()
        print(f"  called B cells by BOTH: {int(both_b):,} - use this as the conservative "
              f"count")

    for c in [x.strip() for x in args.extra_cols.split(",") if x.strip()]:
        v = h5_obs(args.obj, c)
        if v is None:
            continue
        vc = pd.Series(v).astype(str).value_counts()
        print(f"\n`{c}`: {len(vc)} levels, top -> {dict(list(vc.items())[:6])}")

    # the section Zichen flagged as possibly containing a TLS
    hits = sorted({s for s in sec.unique() if "PBC" in s.upper() or "11B" in s.upper()})
    print("\nsections matching PBC or 11b:", hits[:10] if hits else
          "none - check how sections are named here")
    print(f"\nwrote {out.name}_*_by_section.tsv")


if __name__ == "__main__":
    main()
