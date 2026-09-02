"""Liver cell types from `L3_annot`, read through anndata rather than by hand.

Zichen, 2026-09-02: use **L3_annot only** - L1 and L2 are preliminary and best ignored - and
leave the "Low quality" cells out rather than forcing a label onto them, because they
genuinely are low quality. The `<type> score (...)` columns are NOT to be used: they were
rough scanpy score_genes programs used as a guide while annotating.

Read through `anndata`, deliberately. Two columns in this project have already been misread
by hand-rolled h5py: CellTypist labels came back as integer codes, and this object's L2/L3
came back as "Low quality" for every one of 1.8M cells - which contradicts Zichen saying L3
is the column to use, so the reader is the likely culprit rather than the data. anndata
decodes categoricals correctly; use it and stop guessing.

The number this exists to produce: liver's B compartment. Liver joining ccRCC and lung is the
difference between a three-tissue cross-organ claim and a two-tissue one (D30).

  python liver_l3_labels.py --obj <liver.h5ad> --out results/liver_l3
"""
import argparse
import re
from pathlib import Path

import anndata as ad
import pandas as pd

LOWQ = re.compile(r"low.?qual", re.I)
B = re.compile(r"\bB[ _-]?(cell|lymph|plasma)|plasma", re.I)
T = re.compile(r"\bT[ _-]?(cell|lymph)|CD4|CD8|Treg|Tfh|\bNK\b", re.I)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--obj", required=True)
    p.add_argument("--label-col", default="L3_annot")
    p.add_argument("--section-col", default="section")
    p.add_argument("--out", default="results/liver_l3")
    args = p.parse_args()

    a = ad.read_h5ad(args.obj, backed="r")
    print(a)
    obs = a.obs
    if args.label_col not in obs:
        raise SystemExit(f"no `{args.label_col}`; columns are {list(obs.columns)}")

    lab = obs[args.label_col].astype(str)
    print(f"\n{len(lab):,} cells, {lab.nunique()} distinct {args.label_col} values\n")
    vc = lab.value_counts()
    for k, v in vc.items():
        print(f"  {k[:46]:48s} {v:9,d}  {100*v/len(lab):5.2f}%")

    lowq = lab.str.contains(LOWQ)
    keep = ~lowq
    print(f"\nlow quality: {int(lowq.sum()):,} ({100*lowq.mean():.1f}%) - EXCLUDED on "
          f"Zichen's advice, not relabelled")
    print(f"usable cells: {int(keep.sum()):,}")
    if keep.sum() == 0:
        raise SystemExit(
            "every cell is low quality by this column. Either the label is being misread "
            "again, or this is not the right column - ask before going further.")

    u = lab[keep]
    b = int(u.str.contains(B).sum())
    t = int(u.str.contains(T).sum())
    print(f"\nOf the {len(u):,} usable cells:")
    print(f"  B / plasma  {b:9,d}  {100*b/len(u):5.2f}%")
    print(f"  T / NK      {t:9,d}  {100*t/len(u):5.2f}%")
    print("\nB-lineage labels matched:")
    for k, v in u[u.str.contains(B)].value_counts().items():
        print(f"    {k[:44]:46s} {v:8,d}")

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    vc.rename("cells").to_csv(out.with_name(out.name + "_labels.tsv"), sep="\t")

    if args.section_col in obs:
        sec = obs[args.section_col].astype(str)
        per = (pd.DataFrame({"section": sec, "label": lab, "low_quality": lowq})
               .groupby(["section", "label"]).size().rename("cells").reset_index())
        per.to_csv(out.with_name(out.name + "_by_section.tsv"), sep="\t", index=False)
        bs = (pd.DataFrame({"section": sec[keep], "isB": u.str.contains(B)})
              .groupby("section").agg(usable=("isB", "size"), B=("isB", "sum")))
        bs["pct_B"] = (100 * bs.B / bs.usable).round(2)
        print("\nB cells per section (top 12 by count):")
        print(bs.sort_values("B", ascending=False).head(12).to_string())
        hits = [s for s in sec.unique() if "PBC" in s.upper() or "11B" in s.upper()]
        print("\nsections matching PBC or 11b:", sorted(hits)[:12] or "none")
    print(f"\nwrote {out.name}_labels.tsv and {out.name}_by_section.tsv")


if __name__ == "__main__":
    main()
