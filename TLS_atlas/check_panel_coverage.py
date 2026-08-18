"""Which sections can actually be graded, and how much memory will it take?

Run this BEFORE submitting grade_tls_array.sh. The atlas grading rule needs four genes
-- CR2/FCER2 (step 1, FDC presence) and BCL6/MKI67 (step 2, germinal centre) -- and the
corpus does not use one panel throughout: the first smoke test (AX10-SKI-0-FFPE-1-S6,
2026-08-18) was missing CR2 and BCL6, i.e. one gene from each step. A section missing any
of the four is dropped by grade_tls_corpus.py, so it is worth knowing which ones those are
before spending 184 jobs rather than after.

Cheap by design: opens each section's h5 and reads only the gene-name list and the array
*shapes*. No expression is read, so the whole corpus takes minutes.

Also estimates peak memory per section, since grade_tls_section.py loads the full sparse
matrix -- that is what right-sizes the array's -M instead of guessing.

Writes a per-section TSV and prints a per-tissue summary. Runs in sigmma2.
"""
import argparse

import h5py
import numpy as np
import pandas as pd

import tls_common as tc

FDC_MARKERS = ["CR2", "FCER2"]
GC_MARKERS = ["BCL6", "MKI67"]
# not used by the grader; reported because D4 flags them as the organisation axis
EXTRA = ["AICDA", "CXCL13", "CXCR5", "LAMP3", "PDCD1", "CD21", "CD23"]


def peek(spatial_h5):
    """Gene names + matrix shape/dtypes, without reading any expression."""
    with h5py.File(spatial_h5, "r") as h:
        names = [g.decode() if isinstance(g, bytes) else str(g)
                 for g in h["var/gene_name"][:]]
        data, idx, indptr = h["X/data"], h["X/indices"], h["X/indptr"]
        n_cells = indptr.shape[0] - 1
        nnz = data.shape[0]
        # what tc.read_spatial() will hold: the three CSR arrays ...
        gb = (nnz * data.dtype.itemsize + nnz * idx.dtype.itemsize
              + (n_cells + 1) * indptr.dtype.itemsize) / 1e9
        # ... plus one dense float64 column per grading marker, densified one at a time
        gb += 4 * n_cells * 8 / 1e9
    return names, n_cells, nnz, gb


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--headroom", type=float, default=2.5,
                   help="multiplier on the estimate; scanpy copies the matrix, so >1")
    p.add_argument("--out", default=None)
    args = p.parse_args()

    markers = FDC_MARKERS + GC_MARKERS
    df = tc.load_corpus()
    rows = []
    for i, r in enumerate(df.itertuples(), start=1):
        try:
            names, n_cells, nnz, gb = peek(r.spatial_h5)
        except Exception as e:  # unreadable section: report, never skip silently
            rows.append({"idx": i, "section": r.sample_name, "tissue": r.tissue,
                         "error": f"{type(e).__name__}: {e}"})
            continue
        present = set(names)
        row = {"idx": i, "section": r.sample_name, "tissue": r.tissue,
               "n_cells": n_cells, "n_genes": len(names),
               "est_gb": round(gb * args.headroom, 2), "error": ""}
        row.update({g: (g in present) for g in markers + EXTRA})
        row["step1_ok"] = all(g in present for g in FDC_MARKERS)
        row["step2_ok"] = all(g in present for g in GC_MARKERS)
        row["gradeable"] = row["step1_ok"] and row["step2_ok"]
        row["missing"] = ",".join(g for g in markers if g not in present)
        rows.append(row)
        print(f"[{i}/{len(df)}] {r.sample_name}: "
              f"{'OK' if row['gradeable'] else 'MISSING ' + row['missing']}", flush=True)

    out = pd.DataFrame(rows)
    dest = args.out or (tc.out_root / "panel_coverage.tsv")
    out.to_csv(dest, sep="\t", index=False)

    failed = out[out["error"].astype(bool)]
    ok = out[~out["error"].astype(bool)]
    if len(ok) == 0:
        raise SystemExit(f"no section could be read; first error: "
                         f"{failed['error'].iloc[0] if len(failed) else 'none'}")

    print("\n=== gradeable sections by tissue ===")
    tab = (ok.groupby("tissue")
             .agg(sections=("section", "size"),
                  gradeable=("gradeable", "sum"),
                  step1_only=("step1_ok", "sum"),
                  step2_only=("step2_ok", "sum"),
                  max_cells=("n_cells", "max"),
                  max_est_gb=("est_gb", "max"))
             .sort_values("gradeable", ascending=False))
    print(tab.to_string())

    n_ok = int(ok["gradeable"].sum())
    print(f"\n{n_ok}/{len(ok)} sections have all four grading markers "
          f"({100 * n_ok / len(ok):.0f}%)")
    for g in markers:
        print(f"  {g:>6}: present in {int(ok[g].sum())}/{len(ok)} sections")
    if (~ok["gradeable"]).any():
        print("\nmissing-marker patterns:")
        print(ok.loc[~ok["gradeable"], "missing"].value_counts().to_string())

    hi = ok.loc[ok["est_gb"].idxmax()]
    print(f"\nlargest section: {hi['section']} ({hi['tissue']}, "
          f"{int(hi['n_cells']):,} cells) -> estimate {hi['est_gb']} GB "
          f"at {args.headroom}x headroom")
    print(f"suggested -M for grade_tls_array.sh: {int(np.ceil(hi['est_gb']) * 1000)}")
    if len(failed):
        print(f"\n{len(failed)} section(s) UNREADABLE -- not counted above:")
        print(failed[["idx", "section", "error"]].to_string(index=False))
    print(f"\n-> {dest}")


if __name__ == "__main__":
    main()
