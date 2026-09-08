"""Attach a manual annotation that lives in an external csv, not in the object's obs.

Lung's cellassign labels are in a 4.4 GB csv keyed on (sample_id, cell_id). Our corpus section
names carry a trailing block/slide suffix that the csv drops, so `TB16_0507_LLL_G-S7` has to be
matched to `TB16_0507_LLL_G`. The suffix rule is applied and REPORTED, never assumed: the join
rate per section is printed so a silent mismatch cannot pass as a low overlap.

Join is on the PAIR (section, cell_id). cell_id alone is a Xenium barcode and repeats across
sections.
"""
from __future__ import annotations
import argparse, os, re, sys
import numpy as np, pandas as pd

SPECS = {
    "lung": dict(
        csv="/nfs/pam_01/team348/dp26/Xenium_Lung_PA/cellassign_result/"
            "cellassign_full_result_xenium_merged_Oct_parsed_filtered_29Nov25.csv",
        cell_col="cell_id", sample_col="sample_id",
        label_col="cellassign_pred_max", score_col="cellassign_score",
    ),
}


def strip_suffix(s: str) -> str:
    """`TB16_0507_LLL_G-S7` -> `TB16_0507_LLL_G`; `TB16-0266_RUL_M_s2` -> `TB16-0266_RUL_M`."""
    return re.sub(r"[-_][Ss]\d+$", "", s)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cohort", choices=sorted(SPECS))
    ap.add_argument("--in-dir", default="/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/celltypist_cohorts")
    ap.add_argument("--out-dir", default="/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/celltypist_cohorts")
    a = ap.parse_args()
    sp = SPECS[a.cohort]

    path = os.path.join(a.in_dir, f"{a.cohort}.parquet")
    df = pd.read_parquet(path)
    print(f"{a.cohort}: {len(df):,} annotated cells, "
          f"{df['section'].nunique()} sections", flush=True)

    want = {strip_suffix(s): s for s in df["section"].unique()}
    print("  section key mapping:")
    for k, v in want.items():
        print(f"     {v}  ->  {k}")

    use = [sp["cell_col"], sp["sample_col"], sp["label_col"]]
    if sp.get("score_col"):
        use.append(sp["score_col"])
    parts = []
    for chunk in pd.read_csv(sp["csv"], usecols=use, chunksize=2_000_000, dtype=str):
        m = chunk[sp["sample_col"]].isin(want)
        if m.any():
            parts.append(chunk[m])
    if not parts:
        sys.exit("no rows matched any section key; the suffix rule is wrong, stopping")
    man = pd.concat(parts, ignore_index=True)
    man["section"] = man[sp["sample_col"]].map(want)
    print(f"  csv rows for these sections: {len(man):,}", flush=True)

    key_l = df["section"].astype(str) + "|" + df["cell_id"].astype(str)
    key_r = man["section"].astype(str) + "|" + man[sp["cell_col"]].astype(str)
    lut = pd.Series(man[sp["label_col"]].to_numpy(), index=key_r)
    lut = lut[~lut.index.duplicated(keep="first")]
    df["manual_celltype"] = key_l.map(lut)

    if sp.get("score_col"):
        s = pd.Series(pd.to_numeric(man[sp["score_col"]], errors="coerce").to_numpy(), index=key_r)
        s = s[~s.index.duplicated(keep="first")]
        df["manual_confidence"] = key_l.map(s).astype("float32")

    hit = df["manual_celltype"].notna()
    print(f"  JOINED {int(hit.sum()):,} / {len(df):,} ({100*hit.mean():.1f}%)", flush=True)
    for sec, g in df.groupby("section"):
        h = g["manual_celltype"].notna()
        print(f"     {sec:28s} {int(h.sum()):>9,} / {len(g):>9,}  {100*h.mean():5.1f}%")
    print("  top manual labels:",
          " | ".join(f"{k} {v:,}" for k, v in df["manual_celltype"].value_counts().head(6).items()))

    out = os.path.join(a.out_dir, f"{a.cohort}.parquet")
    df.to_parquet(out, index=False)
    print("wrote", out, flush=True)


if __name__ == "__main__":
    main()
