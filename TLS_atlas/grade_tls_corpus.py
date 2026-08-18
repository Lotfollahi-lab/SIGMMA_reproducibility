"""Pool per-section marker stats and call E/P/S TLS maturation (atlas ST rule).

Second half of the transcriptomic grader begun in grade_tls_section.py. The atlas
fits both k-means splits over *every* TLS in the study, not per section, so the call
for one TLS depends on the rest of the cohort -- that pooling is done here.

  --rule kmeans (default, atlas-faithful)
      z-score each marker across all pooled TLSs, then
      step 1: KMeans(k=2) on (z_CR2, z_FCER2)          -> E-TLS vs mature
      step 2: KMeans(k=2) on (z_BCL6, z_MKI67), mature -> P-TLS vs S-TLS
      The higher-centroid cluster is the positive one. Note k=2 *always* returns two
      groups: on a cohort with no true S-TLS it will still label some TLS S-TLS. The
      printed diagnostics (centroid gap, silhouette, raw marker means per cluster)
      are there to make that failure visible rather than silent.

  --rule absolute (the alternative in docs/DECISIONS.md D4)
      a TLS is FDC+ if >= --min-frac of its member cells express any step-1 marker, and
      GC+ if >= --min-frac express any step-2 marker. Cohort-independent, so a section
      can legitimately come back with no mature TLS at all. On the 2026-08-18 run the two
      rules agreed on step 1 to within 3 TLS (70 vs 67), because the data is effectively
      zero/non-zero there rather than continuous.

Marker sets are --fdc-markers/--gc-markers. The atlas step-2 pair BCL6,MKI67 does NOT
work on this corpus: MKI67 supplied the entire split while BCL6 ran backwards, so the
call measured proliferation, not germinal centres (D20). Every run now reports each
marker's share of the separation and warns when one dominates or runs backwards. The
output filename carries the marker sets so runs do not overwrite each other.

Writes grades/grades_st.parquet and, where subtypes/*.parquet exist, prints the
crosstab of this ST grade against the H&E YOLO grade from subtype_tls_section.py.
Runs in sigmma2. Single job, seconds -- not an array.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.cluster import KMeans
from sklearn.metrics import cohen_kappa_score, silhouette_score

import tls_common as tc

FDC_MARKERS = ["CR2", "FCER2"]      # atlas default, overridden by --fdc-markers
GC_MARKERS = ["BCL6", "MKI67"]      # atlas default, overridden by --gc-markers


def stat_col(stat, pct, gene):
    """Column name for a per-TLS marker statistic.

    q95 is the atlas's: the 95th percentile over member cells, so a TLS only scores above
    zero if >5% of its cells express the marker. FDCs are a small minority of a follicle
    and Xenium counts are sparse, which is the likely reason this corpus called 10.7%
    mature against the atlas's 45.5% -- they ran on iStar-imputed Visium, where imputation
    smooths sparse genes. frac_pos (fraction of member cells with any count) is far more
    sensitive to a rare cell type; mean sits between the two.
    """
    return {"q95": f"q{int(pct)}_{gene}",
            "mean": f"mean_{gene}",
            "frac_pos": f"frac_pos_{gene}"}[stat]


def load_marker_stats(pct, fdc, gc, stat):
    d = tc.out_root / "marker_stats"
    files = sorted(d.glob("*.parquet"))
    if not files:
        raise SystemExit(f"no marker stats in {d} -- run grade_tls_section.py first")
    df = pd.concat([pd.read_parquet(f) for f in files], ignore_index=True)
    df = df[df["tls_id"].notna()].reset_index(drop=True)
    for g in fdc + gc:
        col = stat_col(stat, pct, g)
        if col not in df.columns:
            raise SystemExit(
                f"{col} not in the marker stats. Either --pct differs from the run, or "
                f"{g} was never extracted -- add it to ALT_MARKERS in grade_tls_section.py "
                "and re-run grade_tls_array.sh with --overwrite.")
    if "n_genes" not in df.columns:
        raise SystemExit("n_genes missing from marker stats -- these were written before "
                         "the panel-size check existed. Re-run grade_tls_array.sh with "
                         "--overwrite so absent markers can be told apart from zeros.")
    return df, len(files)


def zscore(df, cols, groups=None):
    """z-score each column across all pooled TLSs, or within each group."""
    out = pd.DataFrame(index=df.index)
    for c in cols:
        v = df[c].astype(float)
        if groups is None:
            sd = v.std(ddof=0)
            out["z_" + c] = (v - v.mean()) / sd if sd > 0 else 0.0
        else:
            out["z_" + c] = v.groupby(groups).transform(
                lambda s: (s - s.mean()) / s.std(ddof=0) if s.std(ddof=0) > 0 else s * 0.0)
    return out


def kmeans_split(Z, seed):
    """KMeans(k=2); returns bool positive-mask plus diagnostics. Positive = higher centroid."""
    km = KMeans(n_clusters=2, random_state=seed, n_init=10).fit(Z)
    pos_lab = int(np.argmax(km.cluster_centers_.mean(axis=1)))
    pos = km.labels_ == pos_lab
    gap = float(np.linalg.norm(km.cluster_centers_[0] - km.cluster_centers_[1]))
    sil = float(silhouette_score(Z, km.labels_)) if len(set(km.labels_)) > 1 and len(Z) > 2 else np.nan
    # Which marker actually drove the split? A 2-marker step where one marker supplies
    # ~all of the centroid separation is not measuring what its name says -- that is
    # exactly how the atlas GC step failed here, MKI67 doing everything while BCL6 ran
    # backwards (D20). Reported every run so it cannot pass unnoticed again.
    d = np.abs(km.cluster_centers_[0] - km.cluster_centers_[1])
    share = (d / d.sum()).tolist() if d.sum() > 0 else [np.nan] * len(d)
    return pos, {"centroid_gap": gap, "silhouette": sil, "share": share,
                 "centroids": km.cluster_centers_.round(3).tolist(),
                 "n_pos": int(pos.sum()), "n_neg": int((~pos).sum())}


def report(step, markers, diag, df, pos, pct, stat):
    print(f"\n-- {step} ({' , '.join(markers)}) --")
    print(f"   n = {len(df)}   positive = {diag['n_pos']}   negative = {diag['n_neg']}")
    print(f"   centroid gap = {diag['centroid_gap']:.3f}   silhouette = {diag['silhouette']:.3f}")
    print(f"   centroids (z) = {diag['centroids']}")
    flipped = []
    for g, sh in zip(markers, diag["share"]):
        col = stat_col(stat, pct, g)
        hi, lo = df.loc[pos, col].mean(), df.loc[~pos, col].mean()
        print(f"   raw {col}: positive mean {hi:.3f}   negative mean {lo:.3f}   "
              f"drives {100 * sh:.0f}% of the split")
        if hi < lo:
            flipped.append(g)
    if flipped:
        print(f"   *** WARNING: {', '.join(flipped)} is HIGHER in the negative group. "
              "This step is not measuring what its name says.")
    if max(diag["share"]) > 0.8 and len(markers) > 1:
        lead = markers[int(np.argmax(diag["share"]))]
        print(f"   *** WARNING: {lead} supplies {100 * max(diag['share']):.0f}% of the "
              "separation -- effectively a one-marker split.")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--rule", default="kmeans", choices=["kmeans", "absolute"])
    p.add_argument("--fdc-markers", default=",".join(FDC_MARKERS),
                   help="step 1 markers, comma-separated")
    p.add_argument("--gc-markers", default=",".join(GC_MARKERS),
                   help="step 2 markers. The atlas pair BCL6,MKI67 fails on this corpus "
                        "(D20); AICDA,BCL6 is the specific-GC alternative")
    p.add_argument("--fit-scope", default="corpus", choices=["corpus", "tissue"],
                   help="kmeans only: pool all TLS (atlas) or fit within each tissue")
    p.add_argument("--min-frac", type=float, default=0.05,
                   help="absolute rule: min fraction of member cells expressing a marker")
    p.add_argument("--min-panel-genes", type=int, default=1000,
                   help="sections with fewer genes are a different, smaller panel: a "
                        "missing marker there was never assayed, so they are excluded "
                        "rather than zero-filled. The corpus splits at 470 vs 4,043")
    p.add_argument("--min-cells", type=int, default=20,
                   help="TLS with fewer member cells are graded but flagged as unreliable")
    p.add_argument("--stat", default="q95", choices=["q95", "mean", "frac_pos"],
                   help="per-TLS statistic the split runs on. q95 is the atlas's and is "
                        "a harsh bar for rare cells on sparse counts; frac_pos is the "
                        "sensitive alternative (see D22)")
    p.add_argument("--pct", type=float, default=95.0)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--out", default=None)
    args = p.parse_args()

    fdc = [g.strip() for g in args.fdc_markers.split(",") if g.strip()]
    gc = [g.strip() for g in args.gc_markers.split(",") if g.strip()]
    df, n_sections = load_marker_stats(args.pct, fdc, gc, args.stat)
    print(f"statistic: {args.stat}   step 1 markers: {fdc}   step 2 markers: {gc}")
    print(f"{len(df)} TLS from {n_sections} sections, {df['tissue'].nunique()} tissues")

    fdc_cols = [stat_col(args.stat, args.pct, g) for g in fdc]
    gc_cols = [stat_col(args.stat, args.pct, g) for g in gc]
    df["grade_st"] = pd.NA
    df["grade_reason"] = ""

    # A missing marker means one of two different things, and n_genes distinguishes them
    # (measured 2026-08-18, panel_coverage.tsv). Sections carrying the ~5K Xenium panel
    # hold 4,043-4,949 genes, scattered -- dozens of distinct counts within one tissue,
    # and adjacent sections of the same block differing. That is per-section dropping of
    # zero-count genes, so an absent marker there was measured and found to be zero:
    # no FDCs / no germinal centre, i.e. positive evidence for E-TLS. A second group holds
    # 253-470 genes -- all HEST sections, ~8 CTCL, 1 GBM -- which is a genuinely different,
    # smaller panel where the marker was never assayed. The gap between 470 and 4,043 is
    # what --min-panel-genes cuts; nothing in the corpus lies near the default.
    small = df["n_genes"] < args.min_panel_genes
    if small.any():
        df.loc[small, "grade_reason"] = "small panel: marker never assayed"
        print(f"\n{int(small.sum())} TLS on small-panel sections (< {args.min_panel_genes} "
              f"genes) excluded -- markers not assayed, absence is uninformative")
        print(df.loc[small].groupby("tissue")["section"].nunique().to_string())

    big = ~small
    filled = int(df.loc[big, fdc_cols + gc_cols].isna().sum().sum())
    if filled:
        print(f"\n{filled} missing marker value(s) on full-panel sections set to 0 "
              f"(gene dropped by per-section filtering = zero counts everywhere)")
        for c in fdc_cols + gc_cols:
            n = int(df.loc[big, c].isna().sum())
            if n:
                print(f"   {c}: {n} TLS")
        df.loc[big, fdc_cols + gc_cols] = df.loc[big, fdc_cols + gc_cols].fillna(0.0)
        frac_cols = [c for c in df.columns if c.startswith("frac_pos_")]
        df.loc[big, frac_cols] = df.loc[big, frac_cols].fillna(0.0)

    complete = big & df[fdc_cols + gc_cols].notna().all(axis=1)
    work = df[complete].copy()
    if len(work) == 0:
        raise SystemExit("no TLS is gradeable: every section is below --min-panel-genes")
    print(f"\ngradeable: {len(work)}/{len(df)} TLS across "
          f"{work['section'].nunique()} sections, {work['tissue'].nunique()} tissues")

    if args.rule == "kmeans":
        groups = work["tissue"] if args.fit_scope == "tissue" else None
        Z = zscore(work, fdc_cols + gc_cols, groups)
        mature, d1 = kmeans_split(Z[["z_" + c for c in fdc_cols]].to_numpy(), args.seed)
        report("step 1  E-TLS vs mature", fdc, d1, work, mature, args.pct, args.stat)

        sub = work[mature]
        Zs = Z.loc[sub.index, ["z_" + c for c in gc_cols]].to_numpy()
        gc_markers = gc
        if len(sub) >= 2:
            is_gc, d2 = kmeans_split(Zs, args.seed)
            report("step 2  P-TLS vs S-TLS", gc_markers, d2, sub, is_gc, args.pct, args.stat)
        else:
            is_gc = np.zeros(len(sub), bool)
            print(f"\n-- step 2 skipped: only {len(sub)} mature TLS --")

        grade = pd.Series("E-TLS", index=work.index)
        grade[sub.index] = np.where(is_gc, "S-TLS", "P-TLS")
        for c in Z.columns:
            work[c] = Z[c]
    else:
        fp = lambda g: work[f"frac_pos_{g}"].fillna(0.0)
        import functools, operator
        any_over = lambda gs: functools.reduce(
            operator.or_, [fp(g) >= args.min_frac for g in gs])
        fdc_pos = any_over(fdc)
        gc_pos = any_over(gc)
        grade = pd.Series("E-TLS", index=work.index)
        grade[fdc_pos & ~gc_pos] = "P-TLS"
        grade[fdc_pos & gc_pos] = "S-TLS"
        print(f"\n-- absolute rule, min_frac = {args.min_frac} --")
        print(f"   FDC+ {int(fdc_pos.sum())}/{len(work)}   GC+ {int(gc_pos.sum())}/{len(work)}")

    work["grade_st"] = grade
    work["low_cells"] = work["n_cells"] < args.min_cells
    df = df.drop(columns=["grade_st"]).merge(
        work[["tls_id", "grade_st", "low_cells"]
             + [c for c in work.columns if c.startswith("z_")]],
        on="tls_id", how="left")

    vc = df["grade_st"].value_counts(dropna=False).to_dict()
    print("\nST grade:", vc)
    graded = int(sum(v for k, v in vc.items() if isinstance(k, str)))
    mature = int(sum(v for k, v in vc.items() if k in ("P-TLS", "S-TLS")))
    if graded:
        print(f"mature rate: {mature}/{graded} = {100 * mature / graded:.1f}%  "
              f"(atlas reports 45.5%: 31.0% P + 14.5% S)")
    if df["low_cells"].fillna(False).any():
        n = int(df["low_cells"].fillna(False).sum())
        print(f"  ({n} graded from < {args.min_cells} cells -- 95th pct is unstable there)")

    # compare against the H&E YOLO grader, where it has run
    sub_files = tc.resolve_glob("subtypes")
    if sub_files:
        yolo = pd.concat([pd.read_parquet(f) for f in sub_files], ignore_index=True)
        keep = [c for c in ["tls_id", "tls_subtype", "step1_conf", "step2_conf"]
                if c in yolo.columns]
        m = df.merge(yolo[keep], on="tls_id", how="inner").dropna(subset=["grade_st",
                                                                         "tls_subtype"])
        if len(m):
            print(f"\n=== ST grade vs H&E YOLO grade, n = {len(m)} ===")
            ct = pd.crosstab(m["grade_st"], m["tls_subtype"],
                             rownames=["ST (this script)"], colnames=["YOLO (H&E)"])
            print(ct.to_string())
            agree = float((m["grade_st"] == m["tls_subtype"]).mean())
            kappa = cohen_kappa_score(m["grade_st"], m["tls_subtype"])
            print(f"\nexact agreement {agree:.3f}   Cohen kappa {kappa:.3f}")
            bin_st = m["grade_st"].ne("E-TLS")
            bin_yo = m["tls_subtype"].ne("E-TLS")
            print(f"E vs mature only: agreement {float((bin_st == bin_yo).mean()):.3f}   "
                  f"kappa {cohen_kappa_score(bin_st, bin_yo):.3f}")
            df = df.merge(yolo[keep], on="tls_id", how="left")
    else:
        print("\n(no subtypes/*.parquet -- skipping comparison with the YOLO grader)")

    tag = f"{args.rule}_{args.stat}_{'-'.join(fdc)}_{'-'.join(gc)}".lower()
    out = (Path(args.out) if args.out
           else tc.out_root / "grades" / f"grades_st_{tag}.parquet")
    out.parent.mkdir(parents=True, exist_ok=True)
    df.to_parquet(out, index=False)
    print(f"\n-> {out}")


if __name__ == "__main__":
    main()
