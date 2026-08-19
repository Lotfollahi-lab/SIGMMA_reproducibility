"""Grade TLS maturation for one section from expression (atlas ST rule).

Companion to subtype_tls_section.py, which grades the same TLSs from H&E using the
atlas's shipped YOLO classifiers. This implements the *other* grader in the paper --
the transcriptomic one (Cho et al., Science 2026, methods "TLS classification and
transcriptomic profiling"):

    per TLS, 95th pct of CR2/FCER2 over member cells   -> KMeans(k=2) -> E-TLS vs mature
    per mature TLS, 95th pct of BCL6/MKI67             -> KMeans(k=2) -> P-TLS vs S-TLS

Both k-means fits are pooled over *all* TLSs in the study, so this script does only
the per-section half: it writes each TLS's 95th-percentile marker values. The fits
and the E/P/S calls happen in grade_tls_corpus.py once every section has run.

Component membership is not stored in detections/*.parquet, so it is re-derived by
re-running detect_tls_section.detect() with the same parameters. The recovered
tls_ids are checked against the stored detections and the script aborts on mismatch
-- pass the same --signature/--grid-px/--smooth/--k/--n-top/--min-area-um2/--seed
you detected with (--score included; see D19). Runs in sigmma2: CPU only, no H&E,
no model.
"""
import argparse

import numpy as np
import pandas as pd

import tls_common as tc
from detect_tls_section import detect, mpp, signature_score

# atlas grading markers: step 1 splits on FDC presence, step 2 on germinal centre
FDC_MARKERS = ["CR2", "FCER2"]
GC_MARKERS = ["BCL6", "MKI67"]
# Not used by the atlas rule. Extracted anyway so grade_tls_corpus.py can swap markers
# without re-running 184 jobs -- AICDA is the specific germinal-centre marker (activation-
# induced deaminase, class-switch recombination) and LAMP3 marks the DC-LAMP+ DCs that
# define an early TLS in Fridman's scheme. The 2026-08-18 run showed the atlas's own GC
# pair failing here: MKI67 drove the whole split while BCL6 ran backwards (D20).
ALT_MARKERS = ["AICDA", "LAMP3"]


def marker_columns(X, names, markers):
    """Densify just the grading markers once. Missing markers map to None."""
    idx = {g: i for i, g in enumerate(names)}
    return {g: (None if idx.get(g) is None
                else np.asarray(X[:, idx[g]].toarray()).ravel())
            for g in markers}


def per_tls_marker_stats(cols, members, pct=95.0):
    """95th pct / mean / detection rate of each marker over one TLS's member cells.

    X is log1p (tls_common.read_spatial), matching the atlas's log-transform up to a
    constant factor -- grade_tls_corpus.py z-scores each marker, and z-scoring is
    invariant to the log base, so log1p vs log2 makes no difference to the call.
    Absent markers give NaN here and are reported. Whether NaN means "measured as zero"
    or "not on this panel" cannot be decided per section -- it depends on the section's
    gene count relative to the rest of the corpus -- so that call is left to
    grade_tls_corpus.py, which is why n_genes is recorded alongside.
    """
    stats, missing = {}, []
    for g, col in cols.items():
        if col is None:
            missing.append(g)
            stats[f"q{int(pct)}_{g}"] = np.nan
            stats[f"mean_{g}"] = np.nan
            stats[f"frac_pos_{g}"] = np.nan
            continue
        v = col[members]
        stats[f"q{int(pct)}_{g}"] = float(np.percentile(v, pct))
        stats[f"mean_{g}"] = float(v.mean())
        stats[f"frac_pos_{g}"] = float((v > 0).mean())
    return stats, missing


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--idx", type=int, required=True)
    # these must match the detection run, or membership will not line up
    p.add_argument("--signature", default="lymphoid", choices=["lymphoid", "tls"])
    p.add_argument("--score", default="score_genes",
                   choices=["score_genes", "mean", "score_genes_prop"])
    p.add_argument("--grid-px", type=int, default=32)
    p.add_argument("--smooth", type=float, default=1.0)
    p.add_argument("--k", type=int, default=5)
    p.add_argument("--n-top", type=int, default=1)
    p.add_argument("--min-area-um2", type=float, default=10000.0)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--pct", type=float, default=95.0,
                   help="within-TLS percentile; 95 is the atlas value")
    p.add_argument("--overwrite", action="store_true")
    args = p.parse_args()

    df = tc.load_corpus()
    row = df.iloc[args.idx - 1]
    section = row["sample_name"]
    det_pq = tc.resolve("detections", f"{section}.parquet")
    out_pq = tc.out_root / "marker_stats" / f"{section}.parquet"
    out_pq.parent.mkdir(parents=True, exist_ok=True)

    if out_pq.exists() and not args.overwrite:
        print(f"[{args.idx}] {section}: marker stats exist, skipping")
        return
    if not det_pq.exists():
        raise SystemExit(f"[{args.idx}] {section}: no detections at {det_pq} "
                         "-- run detect_tls_section.py first")

    markers = FDC_MARKERS + GC_MARKERS + ALT_MARKERS
    det = pd.read_parquet(det_pq)
    if len(det) == 0:
        cols = ["tls_id", "section", "tissue", "n_cells", "n_genes"]
        cols += [f"{s}_{g}" for g in markers
                 for s in (f"q{int(args.pct)}", "mean", "frac_pos")]
        pd.DataFrame(columns=cols).to_parquet(out_pq, index=False)
        print(f"[{args.idx}] {section}: no TLS to grade")
        return

    xy, names, X = tc.read_spatial(row["spatial_h5"])
    genes = [g for g in tc.load_tls_signature(args.signature) if g in set(names)]
    score = signature_score(X, names, genes, args.score, args.seed)

    min_cells = max(1, int(round(args.min_area_um2 / (args.grid_px * mpp) ** 2)))
    lab, cell_comp, n = detect(xy, score, args.grid_px, args.smooth, args.k,
                               args.n_top, min_cells)

    # rebuild the same keep-rule detect_tls_section.py applies, to recover membership
    membership = {}
    for comp in range(1, n + 1):
        ys, xs = np.where(lab == comp)
        if len(xs) < min_cells:
            continue
        membership[f"{section}:{comp}"] = cell_comp == comp

    stored = set(det["tls_id"])
    if set(membership) != stored:
        raise SystemExit(
            f"[{args.idx}] {section}: re-derived TLS set does not match "
            f"{det_pq.name} ({len(membership)} vs {len(stored)}; symmetric diff "
            f"{len(set(membership) ^ stored)}). Re-run with the same --signature/"
            "--score/--grid-px/--smooth/--k/--n-top/--min-area-um2/--seed used for detection.")

    cols = marker_columns(X, names, markers)
    rows, missing_any = [], set()
    for r in det.itertuples():
        members = membership[r.tls_id]
        stats, missing = per_tls_marker_stats(cols, members, args.pct)
        missing_any.update(missing)
        rows.append({"tls_id": r.tls_id, "section": section, "tissue": r.tissue,
                     "n_cells": int(members.sum()), "n_genes": len(names), **stats})

    out = pd.DataFrame(rows)
    out.to_parquet(out_pq, index=False)
    miss = f"; MISSING FROM PANEL: {sorted(missing_any)}" if missing_any else ""
    print(f"[{args.idx}] {section}: {len(out)} TLS, "
          f"{len(markers) - len(missing_any)}/{len(markers)} markers -> {out_pq}{miss}",
          flush=True)


if __name__ == "__main__":
    main()
