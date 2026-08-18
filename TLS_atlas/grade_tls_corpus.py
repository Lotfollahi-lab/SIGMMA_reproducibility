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
      a TLS is FDC+ if >= --min-frac of its member cells express CR2 or FCER2, and
      GC+ if >= --min-frac express BCL6 or MKI67. Cohort-independent, so a section
      can legitimately come back with no mature TLS at all.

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

FDC_MARKERS = ["CR2", "FCER2"]
GC_MARKERS = ["BCL6", "MKI67"]


def load_marker_stats(pct):
    d = tc.out_root / "marker_stats"
    files = sorted(d.glob("*.parquet"))
    if not files:
        raise SystemExit(f"no marker stats in {d} -- run grade_tls_section.py first")
    df = pd.concat([pd.read_parquet(f) for f in files], ignore_index=True)
    df = df[df["tls_id"].notna()].reset_index(drop=True)
    for g in FDC_MARKERS + GC_MARKERS:
        col = f"q{int(pct)}_{g}"
        if col not in df.columns:
            raise SystemExit(f"{col} missing -- marker stats written with a different --pct?")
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
    return pos, {"centroid_gap": gap, "silhouette": sil,
                 "centroids": km.cluster_centers_.round(3).tolist(),
                 "n_pos": int(pos.sum()), "n_neg": int((~pos).sum())}


def report(step, markers, diag, df, pos, pct):
    print(f"\n-- {step} ({' , '.join(markers)}) --")
    print(f"   n = {len(df)}   positive = {diag['n_pos']}   negative = {diag['n_neg']}")
    print(f"   centroid gap = {diag['centroid_gap']:.3f}   silhouette = {diag['silhouette']:.3f}")
    print(f"   centroids (z) = {diag['centroids']}")
    for g in markers:
        col = f"q{int(pct)}_{g}"
        print(f"   raw {col}: positive mean {df.loc[pos, col].mean():.3f}   "
              f"negative mean {df.loc[~pos, col].mean():.3f}")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--rule", default="kmeans", choices=["kmeans", "absolute"])
    p.add_argument("--fit-scope", default="corpus", choices=["corpus", "tissue"],
                   help="kmeans only: pool all TLS (atlas) or fit within each tissue")
    p.add_argument("--min-frac", type=float, default=0.05,
                   help="absolute rule: min fraction of member cells expressing a marker")
    p.add_argument("--min-cells", type=int, default=20,
                   help="TLS with fewer member cells are graded but flagged as unreliable")
    p.add_argument("--pct", type=float, default=95.0)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--out", default=None)
    args = p.parse_args()

    df, n_sections = load_marker_stats(args.pct)
    print(f"{len(df)} TLS from {n_sections} sections, {df['tissue'].nunique()} tissues")

    fdc_cols = [f"q{int(args.pct)}_{g}" for g in FDC_MARKERS]
    gc_cols = [f"q{int(args.pct)}_{g}" for g in GC_MARKERS]
    df["grade_st"] = pd.NA
    df["grade_reason"] = ""

    complete = df[fdc_cols + gc_cols].notna().all(axis=1)
    if not complete.all():
        absent = [c for c in fdc_cols + gc_cols if df[c].isna().any()]
        print(f"WARNING: {(~complete).sum()} TLS dropped, markers off panel: {absent}")
        df.loc[~complete, "grade_reason"] = "marker off panel"
    work = df[complete].copy()
    if len(work) == 0:
        raise SystemExit("no TLS has all four grading markers on panel")

    if args.rule == "kmeans":
        groups = work["tissue"] if args.fit_scope == "tissue" else None
        Z = zscore(work, fdc_cols + gc_cols, groups)
        mature, d1 = kmeans_split(Z[["z_" + c for c in fdc_cols]].to_numpy(), args.seed)
        report("step 1  E-TLS vs mature", FDC_MARKERS, d1, work, mature, args.pct)

        sub = work[mature]
        Zs = Z.loc[sub.index, ["z_" + c for c in gc_cols]].to_numpy()
        if len(sub) >= 2:
            gc, d2 = kmeans_split(Zs, args.seed)
            report("step 2  P-TLS vs S-TLS", GC_MARKERS, d2, sub, gc, args.pct)
        else:
            gc = np.zeros(len(sub), bool)
            print(f"\n-- step 2 skipped: only {len(sub)} mature TLS --")

        grade = pd.Series("E-TLS", index=work.index)
        grade[sub.index] = np.where(gc, "S-TLS", "P-TLS")
        for c in Z.columns:
            work[c] = Z[c]
    else:
        fp = lambda g: work[f"frac_pos_{g}"].fillna(0.0)
        fdc_pos = (fp("CR2") >= args.min_frac) | (fp("FCER2") >= args.min_frac)
        gc_pos = (fp("BCL6") >= args.min_frac) | (fp("MKI67") >= args.min_frac)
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

    print("\nST grade:", df["grade_st"].value_counts(dropna=False).to_dict())
    if df["low_cells"].fillna(False).any():
        n = int(df["low_cells"].fillna(False).sum())
        print(f"  ({n} graded from < {args.min_cells} cells -- 95th pct is unstable there)")

    # compare against the H&E YOLO grader, where it has run
    sub_files = sorted((tc.out_root / "subtypes").glob("*.parquet"))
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

    out = (Path(args.out) if args.out
           else tc.out_root / "grades" / f"grades_st_{args.rule}.parquet")
    out.parent.mkdir(parents=True, exist_ok=True)
    df.to_parquet(out, index=False)
    print(f"\n-> {out}")


if __name__ == "__main__":
    main()
