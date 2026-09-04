"""Harmonise eight donated annotation vocabularies onto one cross-organ category set.

The archetype analysis (TERRA Fig. 6 recipe) needs every tissue described in the SAME
feature space: for each cross-organ cell-type category, the distribution of states its
cells adopt in a niche. Our annotations arrived from eight different people with eight
vocabularies, so that shared space does not exist until the labels are mapped.

`docs/CELLTYPE_MAP.tsv` is that mapping, curated by hand. This script is the other half:
it applies the map, and refuses to let an unreviewed vocabulary through silently.

Three things it checks, because each is a way the archetypes would come out wrong:

  1. COVERAGE - every label present in the object must appear in the map. An unmapped
     label is dropped, and a dropped label is an invisible hole in a niche's composition.
  2. RESOLUTION - a `coarse` label contributes a category count but NO state, and an
     `unresolved` label (adrenocortical 'Lymphoid', glioblastoma 'Myeloid') spans several
     categories and must not be assigned to one. Zeros from a missing label look identical
     to zeros from an absent cell type, and TERRA's within-cell-type normalisation would
     read the first as the second.
  3. VERDICT - per tissue, which of the 11 cross-organ categories are actually resolved.
     A tissue missing B is a control, not a cohort (D30).

  python celltype_map.py --map docs/CELLTYPE_MAP.tsv \
      --annot skin=/path/adata_xenium.h5ad::lvl5_annotation_new13:cell_id --out results/celltype_map
"""
import argparse
import collections
from pathlib import Path

import pandas as pd

from manual_labels_by_tissue import labels_from, parse_annot

# The cross-organ feature space. TERRA's eleven recurring categories, plus what a
# tumour corpus needs. Only these may carry state features.
CROSS_ORGAN = ["T", "B", "plasma", "NK_ILC", "mast", "DC", "neutrophil", "macrophage",
               "fibroblast", "pericyte", "SMC", "endothelial", "lymphatic"]
# `lymphatic` is split from `endothelial`, which TERRA did not do: it is present in all
# four core tissues and carries the HEV/CCL21 machinery a lymphoid aggregate needs.
CONTEXT = ["epithelial", "tumour", "neural", "other"]
NON_FEATURE = ["unassigned", "none", "TBC"]

# A lymphoid aggregate requires a B compartment; the T-zone arm alone is not one.
AGGREGATE_MINIMUM = ["B", "T"]


def load_map(path):
    m = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    dup = m[m.duplicated(["tissue", "source_label"], keep=False)]
    if len(dup):
        raise SystemExit(f"map has duplicate (tissue,label) rows:\n{dup}")
    bad = set(m.category) - set(CROSS_ORGAN + CONTEXT + NON_FEATURE) - {
        "myeloid_unresolved", "stromal_unresolved", "lymphoid_unresolved", "ILC"}
    if bad:
        raise SystemExit(f"map uses categories outside the agreed set: {sorted(bad)}")
    return m


def audit(tissue, counts, m, report):
    """counts: Counter label -> cells, measured from the object itself."""
    sub = m[m.tissue == tissue]
    if sub.empty:
        report.append(f"## {tissue}\n\n**NOT IN THE MAP.** Add its vocabulary before use.\n")
        return None
    lut = sub.set_index("source_label")
    total = sum(counts.values())

    unmapped = {l: n for l, n in counts.items() if l not in lut.index}
    stale = [l for l in lut.index if l not in counts and not l.startswith(("TBC", "(no"))]

    per_cat = collections.Counter()
    fine_cat = collections.Counter()
    for l, n in counts.items():
        if l in lut.index:
            row = lut.loc[l]
            per_cat[row.category] += n
            if row.resolution == "fine":
                fine_cat[row.category] += n

    report.append(f"## {tissue}\n")
    report.append(f"{total:,} labelled cells, {len(counts)} labels, "
                  f"{len(unmapped)} unmapped ({sum(unmapped.values())/max(total,1):.1%} of cells)\n")
    if unmapped:
        report.append("**Unmapped labels — these cells would be silently dropped:**\n")
        for l, n in sorted(unmapped.items(), key=lambda kv: -kv[1]):
            report.append(f"- `{l}` — {n:,}")
        report.append("")
    if stale:
        report.append(f"Map rows not found in the object (renamed or wrong column?): "
                      f"{', '.join('`'+s+'`' for s in stale)}\n")

    resolved = [c for c in CROSS_ORGAN if fine_cat.get(c, 0) > 0]
    coarse_only = [c for c in CROSS_ORGAN if per_cat.get(c, 0) > 0 and not fine_cat.get(c, 0)]
    absent = [c for c in CROSS_ORGAN if not per_cat.get(c, 0)]

    report.append("| category | cells | state-resolved |")
    report.append("|---|---|---|")
    for c in CROSS_ORGAN + CONTEXT:
        n = per_cat.get(c, 0)
        if n:
            report.append(f"| {c} | {n:,} | {'yes' if fine_cat.get(c,0) else 'no'} |")
    report.append("")

    missing = [c for c in AGGREGATE_MINIMUM if not per_cat.get(c, 0)]
    if missing:
        verdict = f"**CONTROL, not a cohort** — no {', '.join(missing)} compartment."
    elif len(resolved) < 6:
        verdict = (f"**Category counts only** — {len(resolved)} of {len(CROSS_ORGAN)} "
                   f"categories carry states. Enters niche clustering, not state features.")
    else:
        verdict = f"**Usable** — {len(resolved)} of {len(CROSS_ORGAN)} categories state-resolved."
    report.append(f"{verdict}\n")
    if coarse_only:
        report.append(f"Coarse-only (count but no state): {', '.join(coarse_only)}\n")
    if absent:
        report.append(f"Absent from the vocabulary entirely: {', '.join(absent)}\n")

    return dict(tissue=tissue, cells=total, labels=len(counts),
                unmapped_cells=sum(unmapped.values()), resolved=len(resolved),
                has_B=per_cat.get("B", 0), has_T=per_cat.get("T", 0))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--map", default="docs/CELLTYPE_MAP.tsv")
    ap.add_argument("--annot", action="append", default=[],
                    help="tissue=path:section_col:label_col:cell_id_col (as slide_inventory.py)")
    ap.add_argument("--out", default="results/celltype_map")
    a = ap.parse_args()

    m = load_map(a.map)
    report = ["# Cross-organ cell-type map — coverage audit\n",
              f"Map: `{a.map}` · {len(m)} rows · "
              f"{m.flag.eq('REVIEW').sum()} rows flagged REVIEW · "
              f"{m.flag.eq('TODO').sum()} vocabularies still TBC\n"]
    summary = []
    for spec in a.annot:
        tissue, cfg = parse_annot(spec)
        counts, shape = labels_from(cfg)
        print(f"  {tissue}: {len(counts)} labels from {shape}")
        s = audit(tissue, counts, m, report)
        if s:
            s["source"] = shape
            summary.append(s)

    if summary:
        df = pd.DataFrame(summary)
        report.insert(2, "## Summary\n\n" + df.to_markdown(index=False) + "\n")
        df.to_csv(f"{a.out}_summary.tsv", sep="\t", index=False)
    out = Path(f"{a.out}.md")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(report))
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
