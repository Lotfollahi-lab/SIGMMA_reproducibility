"""Cell counts for EVERY tissue in the bank, including the ones corpus_sections.csv skips.

corpus_sections.csv is built by build_corpus_sections.py, which filters to
tls_common.cancer_tissues -- so liver, lung, pancreas, pediatric_ovary, skin and
whole_embryo have no row, no spatial_h5 path, and therefore no countable cells. The paths
were always available in sanger_MANIFEST.csv; nothing ever asked for them.

This enumerates sections from the BANKS (all 14), resolves each against the manifest, and
reads only the obs/var shapes -- no expression matrix is touched, so the whole corpus costs
a couple of minutes.

  python count_cells.py --out results/cell_counts
"""
import argparse
from pathlib import Path

import h5py
import pandas as pd

import tls_common as tc

MANIFEST = Path("/lustre/scratch126/cellgen/lotfollahi/dj16/data/"
                "sanger_in_house_xenium/sanger_MANIFEST.csv")


def shape_of(spatial_h5):
    try:
        with h5py.File(spatial_h5, "r") as h:
            k = h["obs"].attrs.get("_index", "_index")
            k = k.decode() if isinstance(k, bytes) else k
            return int(h["obs"][k].shape[0]), int(h["var/gene_name"].shape[0])
    except Exception as e:
        return None, None


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--manifest", default=str(MANIFEST))
    p.add_argument("--out", default="results/cell_counts")
    args = p.parse_args()

    man = pd.read_csv(args.manifest)
    col = "spatial_preprocessed" if "spatial_preprocessed" in man else None
    if col is None:
        raise SystemExit(f"no spatial_preprocessed column in {args.manifest}; "
                         f"columns are {list(man.columns)[:12]}")
    paths = dict(zip(man["sample_name"].astype(str), man[col]))
    print(f"manifest: {len(paths):,} sections with a spatial path")

    rows = []
    for h5 in sorted(tc.bank_dir.glob("*.h5")):
        tissue = h5.stem
        with h5py.File(h5, "r") as h:
            sids = sorted({v.decode() if isinstance(v, bytes) else str(v)
                           for v in h["section_id"][:]})
        found = 0
        for s in sids:
            sp = paths.get(s)
            n_cells, n_genes = (shape_of(sp) if isinstance(sp, str) else (None, None))
            found += n_cells is not None
            rows.append({"tissue": tissue, "section": s,
                         "in_manifest": "y" if isinstance(sp, str) else "-",
                         "cells": n_cells, "genes": n_genes})
        print(f"  {tissue:26s} {len(sids):4d} sections, {found:4d} readable", flush=True)

    S = pd.DataFrame(rows)
    T = (S.groupby("tissue")
         .agg(sections=("section", "nunique"),
              readable=("cells", lambda x: int(x.notna().sum())),
              cells=("cells", "sum"),
              panel_min=("genes", "min"), panel_max=("genes", "max"))
         .reset_index())
    T["cells"] = T.cells.astype("Int64")
    T["cells_M"] = (T.cells / 1e6).round(2)

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    S.to_csv(out.with_name(out.name + "_sections.tsv"), sep="\t", index=False)
    T.to_csv(out.with_name(out.name + "_tissues.tsv"), sep="\t", index=False)
    print("\n" + T.to_string(index=False))
    print(f"\nTOTAL {int(T.cells.sum()):,} cells over {int(T.readable.sum())} readable "
          f"sections of {int(T.sections.sum())}")
    unread = S[S.cells.isna()]
    if len(unread):
        print(f"\n{len(unread)} sections could not be read. By tissue:")
        print(unread.groupby("tissue").size().to_string())
        print("Usually a section in the bank that the manifest has no path for.")
    print(f"\nwrote {out.name}_tissues.tsv and {out.name}_sections.tsv")


if __name__ == "__main__":
    main()
