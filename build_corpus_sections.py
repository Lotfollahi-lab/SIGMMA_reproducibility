"""Enumerate the SIGMMA embedding-bank sections and resolve their assets.

One row per bank section, restricted to the cancer tissues (tls_common.cancer_tissues);
the non-malignant banks are skipped. Each row carries the tissue, the H&E zarr /
index zarr / spatial h5 paths (from sanger_MANIFEST), and best-effort disease /
patient_id.
"""
from pathlib import Path

import h5py
import pandas as pd

import tls_common as tc

bank_dir = Path("/lustre/scratch126/cellgen/lotfollahi/zh4/SIGMMA/TLS/bank")
manifest_path = Path("/lustre/scratch126/cellgen/lotfollahi/dj16/data/"
                     "sanger_in_house_xenium/sanger_MANIFEST.csv")
liver_meta_path = Path("/lustre/scratch126/cellgen/lotfollahi/zh4/Liver_analysis/"
                       "metadata/james_xenium_metadata_20251115.csv")
out_path = Path("/lustre/scratch126/cellgen/lotfollahi/zh4/SIGMMA/TLS/corpus_sections.csv")


def bank_sections():
    rows = []
    for h5 in sorted(bank_dir.glob("*.h5")):
        tissue = h5.stem
        if tissue not in tc.cancer_tissues:
            continue
        with h5py.File(h5, "r") as h:
            sids = {v.decode() if isinstance(v, bytes) else str(v)
                    for v in h["section_id"][:]}
        for s in sorted(sids):
            rows.append({"sample_name": s, "tissue": tissue})
    return pd.DataFrame(rows)


def main():
    df = bank_sections()

    man = pd.read_csv(manifest_path)[
        ["sample_name", "hematoxylin_eosin_image", "index", "spatial_preprocessed"]]
    man = man.rename(columns={"hematoxylin_eosin_image": "he_zarr",
                              "index": "index_zarr",
                              "spatial_preprocessed": "spatial_h5"})
    df = df.merge(man, on="sample_name", how="left")

    liver = pd.read_csv(liver_meta_path)
    liver_cols = ["disease", "patient_id", "ishak_fibrosis_stage", "sex",
                  "age_at_transplant"]
    liver_cols = [c for c in liver_cols if c in liver.columns]
    liver = liver[["Xenium_ID"] + liver_cols].rename(columns={"Xenium_ID": "sample_name"})
    liver["sample_name"] = liver["sample_name"].astype(str)
    df = df.merge(liver, on="sample_name", how="left")

    # disease: liver gets its clinical label; every other tissue is its own cancer/tissue type.
    df["disease"] = df["disease"].fillna(df["tissue"])

    missing = df["he_zarr"].isna().sum()
    df.to_csv(out_path, index=False)
    print(f"wrote {out_path}  rows={len(df)}  tissues={df['tissue'].nunique()}  "
          f"unresolved_he={missing}")
    print(df.groupby("tissue").size().to_string())


if __name__ == "__main__":
    main()
