"""Section 20: does voting across all 49 models beat picking biologically relevant ones?

Puts three independent annotations on the same cells and compares them at broad level:
  A  manual                        the human annotation, never overwritten
  B  celltypist_allmodels_broad    naive vote over all 49 models, after ontology mapping
  C  celltypist_context_broad      strict majority of models ELIGIBLE for each category

The comparison is deliberately symmetric. Manual is not treated as ground truth, because it is
another independent method with its own vocabulary and its own errors; it is the reference
only in the sense that A-vs-B and A-vs-C are the two quantities worth comparing.

Emits the annotation_comparison_group column your section 12 asks for.
"""
from __future__ import annotations
import argparse, glob, os, sys
import numpy as np, pandas as pd

# Cohorts whose manual annotation is NOT of our cells. Kept in sync with the same set in
# build_consensus_sets.py. Without this, lung's 390 chance cell_id collisions out of 1.65M
# survive into the summary as "manual vs all-models 13.95%" over n=258, which reads as a
# result and is noise.
MANUAL_NOT_OURS = {"lung"}

CTX = "celltypist_context_broad"
ALL = "celltypist_allmodels_broad"
MAN = "manual_broad"
BAD = {"unknown", "other", "ambiguous", "no_consensus"}


def group(man, allm, ctx):
    ok = ~(pd.isna(man) | pd.isna(allm) | pd.isna(ctx))
    g = np.full(len(man), "not_comparable", dtype=object)
    ma, mc, ac = man == allm, man == ctx, allm == ctx
    g = np.where(ok & ma & mc, "all_three_agree", g)
    g = np.where(ok & ~ma & mc, "manual_context_agree_allmodels_differs", g)
    g = np.where(ok & ma & ~mc, "manual_allmodels_agree_context_differs", g)
    g = np.where(ok & ~ma & ~mc & ac, "celltypist_methods_agree_manual_differs", g)
    g = np.where(ok & ~ma & ~mc & ~ac, "all_three_differ", g)
    return g


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--final", default="/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/annotation_final")
    ap.add_argument("--naive", default="/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/naive")
    ap.add_argument("--out", default="/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/annotation_final")
    a = ap.parse_args()

    rows, gr_rows = [], []
    for np_path in sorted(glob.glob(os.path.join(a.naive, "*.parquet"))):
        cohort = os.path.basename(np_path)[:-8]
        fp = os.path.join(a.final, f"{cohort}.parquet")
        if not os.path.exists(fp):
            print(f"skip {cohort}: no context table"); continue

        nv = pd.read_parquet(np_path)
        fin = pd.read_parquet(fp, columns=[MAN, CTX, "celltypist_context_sole_source"])
        fin = fin.iloc[nv["row"].to_numpy()].reset_index(drop=True)
        d = pd.concat([fin, nv.drop(columns=["row"]).reset_index(drop=True)], axis=1)

        for c in (MAN, ALL, CTX):
            d[c] = d[c].where(~d[c].isin(BAD))
        if cohort in MANUAL_NOT_OURS:
            d[MAN] = pd.Series(pd.NA, index=d.index, dtype="object")
            print(f"   manual dropped: {cohort}'s labels are of different physical sections",
                  flush=True)

        d["manual_vs_allmodels_agree"] = d[MAN] == d[ALL]
        d["manual_vs_context_agree"] = d[MAN] == d[CTX]
        d["allmodels_vs_context_agree"] = d[ALL] == d[CTX]
        d["annotation_comparison_group"] = group(d[MAN], d[ALL], d[CTX])

        mA = d[[MAN, ALL]].notna().all(axis=1)
        mC = d[[MAN, CTX]].notna().all(axis=1)
        both = d[[MAN, ALL, CTX]].notna().all(axis=1)
        # the two CellTypist methods can be compared without a manual label, and for a cohort
        # with no usable manual (lung) that is the only comparison there is. Requiring all
        # three here threw away a valid number on 1.4M cells.
        mAC = d[[ALL, CTX]].notna().all(axis=1)
        rows.append(dict(
            cohort=cohort, joined=len(d),
            n_manual_vs_allmodels=int(mA.sum()),
            manual_vs_allmodels_pct=round(100 * (d.loc[mA, MAN] == d.loc[mA, ALL]).mean(), 2) if mA.any() else np.nan,
            n_manual_vs_context=int(mC.sum()),
            manual_vs_context_pct=round(100 * (d.loc[mC, MAN] == d.loc[mC, CTX]).mean(), 2) if mC.any() else np.nan,
            n_three_way=int(both.sum()),
            n_allmodels_vs_context=int(mAC.sum()),
            allmodels_vs_context_pct=round(100 * (d.loc[mAC, ALL] == d.loc[mAC, CTX]).mean(), 2) if mAC.any() else np.nan,
            median_allmodels_vote_frac=round(float(d["celltypist_allmodels_vote_fraction"].median()), 3),
            median_allmodels_entropy=round(float(d["celltypist_allmodels_entropy"].median()), 3),
        ))
        vc = d.loc[both, "annotation_comparison_group"].value_counts()
        for k, v in vc.items():
            gr_rows.append(dict(cohort=cohort, group=k, cells=int(v),
                                pct=round(100 * v / both.sum(), 2)))
        d.to_parquet(os.path.join(a.out, f"{cohort}_threeway.parquet"), index=False)
        print(f"== {cohort}: {len(d):,} joined")
        print(f"   manual vs all-models  {rows[-1]['manual_vs_allmodels_pct']}%  (n={int(mA.sum()):,})")
        print(f"   manual vs context     {rows[-1]['manual_vs_context_pct']}%  (n={int(mC.sum()):,})")
        print(f"   all-models vs context {rows[-1]['allmodels_vs_context_pct']}%  "
              f"(n={int(mAC.sum()):,}, no manual needed)")
        print("   " + " | ".join(f"{k} {100*v/both.sum():.1f}%" for k, v in vc.items()), flush=True)

    if rows:
        s = pd.DataFrame(rows)
        s.to_csv(os.path.join(a.out, "threeway_summary.tsv"), sep="\t", index=False)
        pd.DataFrame(gr_rows).to_csv(os.path.join(a.out, "threeway_groups.tsv"), sep="\t", index=False)
        print("\n", s.to_string(index=False))


if __name__ == "__main__":
    main()
