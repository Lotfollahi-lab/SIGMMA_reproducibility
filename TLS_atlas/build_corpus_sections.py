"""Enumerate the SIGMMA embedding-bank sections and resolve their assets.

One row per bank section: tissue, the H&E zarr / index zarr / spatial h5 paths (from
sanger_MANIFEST), and best-effort disease / patient_id.

By default only the cancer banks are indexed, which is what corpus_sections.csv has always
held. `--all-tissues` indexes every bank instead. That matters more than it sounds: the
filter is the ONLY reason liver, lung, pancreas, pediatric_ovary, skin and whole_embryo have
no row, and therefore no spatial_h5 path, no countable cells, and no way into the ~23 scripts
that start from this file. The banks exist for all 14 tissues and the paths were always in
the manifest.

Filter LATER, not here. An index should describe what exists; deciding what to analyse
belongs at the point of use, where it is visible in the code doing the analysing:

    df = tc.load_corpus()
    df = df[df.tissue.isin(tc.cancer_tissues)]      # or --scope / --tissues on the script

Writes under tc.out_root by default. The previous hard-coded destination was zh4's directory,
which contradicts the rule in tls_common: everything this project writes goes under ss69.

  python build_corpus_sections.py --all-tissues
  python build_corpus_sections.py --all-tissues --out /some/other/path.csv
"""
import argparse
from pathlib import Path

import h5py
import pandas as pd

import tls_common as tc

manifest_path = Path("/lustre/scratch126/cellgen/lotfollahi/dj16/data/"
                     "sanger_in_house_xenium/sanger_MANIFEST.csv")
liver_meta_path = Path("/lustre/scratch126/cellgen/lotfollahi/zh4/Liver_analysis/"
                       "metadata/james_xenium_metadata_20251115.csv")


def bank_sections(bank_dir, all_tissues):
    rows, skipped = [], []
    for h5 in sorted(Path(bank_dir).glob("*.h5")):
        tissue = h5.stem
        if not all_tissues and tissue not in tc.cancer_tissues:
            skipped.append(tissue)
            continue
        with h5py.File(h5, "r") as h:
            sids = {v.decode() if isinstance(v, bytes) else str(v)
                    for v in h["section_id"][:]}
        for s in sorted(sids):
            rows.append({"sample_name": s, "tissue": tissue})
    if skipped:
        print(f"skipped {len(skipped)} non-cancer banks: {', '.join(sorted(skipped))}")
        print("  (pass --all-tissues to index them)")
    return pd.DataFrame(rows)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--all-tissues", action="store_true",
                   help="index every bank, not just tls_common.cancer_tissues")
    p.add_argument("--bank-dir", default=str(tc.bank_dir))
    p.add_argument("--manifest", default=str(manifest_path))
    p.add_argument("--liver-meta", default=str(liver_meta_path))
    p.add_argument("--out", help="default: <out_root>/corpus_sections_all.csv with "
                                 "--all-tissues, else <out_root>/corpus_sections.csv")
    args = p.parse_args()

    out_path = Path(args.out) if args.out else (
        tc.out_root / ("corpus_sections_all.csv" if args.all_tissues
                       else "corpus_sections.csv"))
    if "zh4" in str(out_path):
        raise SystemExit(f"refusing to write to {out_path}: that is zh4's area. "
                         "This project writes under ss69 only (see tls_common).")

    df = bank_sections(args.bank_dir, args.all_tissues)
    print(f"{len(df):,} sections from {df.tissue.nunique()} banks")

    man = pd.read_csv(args.manifest)[
        ["sample_name", "hematoxylin_eosin_image", "index", "spatial_preprocessed"]]
    man = man.rename(columns={"hematoxylin_eosin_image": "he_zarr",
                              "index": "index_zarr",
                              "spatial_preprocessed": "spatial_h5"})
    df = df.merge(man, on="sample_name", how="left")

    # The liver clinical sheet is the ONLY source of patient_id in this project. Nothing
    # about the other tissues prevents the same merge; nobody has written one.
    liver = pd.read_csv(args.liver_meta)
    liver_cols = [c for c in ["disease", "patient_id", "ishak_fibrosis_stage", "sex",
                              "age_at_transplant"] if c in liver.columns]
    liver = liver[["Xenium_ID"] + liver_cols].rename(columns={"Xenium_ID": "sample_name"})
    liver["sample_name"] = liver["sample_name"].astype(str)
    df = df.merge(liver, on="sample_name", how="left")

    # D10 is made here, not observed: `disease` equals `tissue` wherever the liver merge
    # gave nothing. Keep the fallback, but record which rows are real clinical labels.
    df["disease_is_real"] = df["disease"].notna()
    df["disease"] = df["disease"].fillna(df["tissue"])

    out_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_path, index=False)
    print(f"\nwrote {out_path}")
    print(f"  rows={len(df)}  tissues={df.tissue.nunique()}  "
          f"no_he={int(df.he_zarr.isna().sum())}  "
          f"no_spatial={int(df.spatial_h5.isna().sum())}  "
          f"with_patient_id={int(df.patient_id.notna().sum()) if 'patient_id' in df else 0}")
    summary = df.groupby("tissue").agg(
        sections=("sample_name", "nunique"),
        with_spatial=("spatial_h5", lambda x: int(x.notna().sum())),
        with_he=("he_zarr", lambda x: int(x.notna().sum())),
        real_disease=("disease_is_real", "sum"))
    print("\n" + summary.to_string())
    if df.spatial_h5.isna().any():
        miss = df[df.spatial_h5.isna()].groupby("tissue").size()
        print(f"\n{int(df.spatial_h5.isna().sum())} sections have NO spatial_h5 in the "
              f"manifest - they will still be uncountable:")
        print(miss.to_string())


if __name__ == "__main__":
    main()
