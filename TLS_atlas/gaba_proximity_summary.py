"""Aggregate gaba_proximity parquets and run the actual test.

The hypothesis (Hernandez-Verdin et al. 2026): a TLS whose SURROUNDING tissue is
GABA-synthesis-high has a poorer B cell compartment INSIDE it.

  exposure  gaba_ring_0_50   (GABA-synthesis score in the 0-50 um shell outside the TLS)
  outcome   b_frac           (fraction of B-marker-positive cells inside the TLS)

Two things are controlled for, because both would manufacture the effect on their own:

  1. Section. Sections differ in overall GABA level and in B cell content, so a purely
     between-section difference would look like a proximity effect. Reported both as a
     within-section Spearman (per section, then combined) and via section-mean centring.
  2. TLS size. Bigger TLS have both more cells and more surrounding tissue sampled.

A permutation null shuffles the ring exposure WITHIN section, which preserves both the
section structure and the marginal distribution of the exposure.

Underpowered by construction if most TLS come from few sections — the Q1 result already
hit this (305/340 positive tiles from 2 sections). Check n_sections in the output before
believing anything.

  python gaba_proximity_summary.py
  python gaba_proximity_summary.py --exposure gaba_ring_50_100 --outcome gc_score
"""
import argparse

import numpy as np
import pandas as pd
from scipy import stats

import tls_common as tc


def within_section_spearman(df, x, y, min_n):
    """Spearman per section, then a sample-size-weighted mean of Fisher-z. Avoids pooling
    sections with different baselines into one correlation."""
    rows = []
    for sec, g in df.groupby("section"):
        g = g[[x, y]].dropna()
        if len(g) < min_n:
            continue
        rho, p = stats.spearmanr(g[x], g[y])
        if np.isnan(rho):
            continue
        rows.append({"section": sec, "n": len(g), "rho": rho, "p": p})
    per = pd.DataFrame(rows)
    if per.empty:
        return per, np.nan
    z = np.arctanh(per["rho"].clip(-0.999, 0.999))
    w = per["n"] - 3
    combined = float(np.tanh(np.average(z, weights=w.clip(lower=1))))
    return per, combined


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--exposure", default="gaba_ring_0_50")
    p.add_argument("--outcome", default="b_frac")
    p.add_argument("--min-cells-bbox", type=int, default=20,
                   help="drop TLS with too few cells for a stable fraction")
    p.add_argument("--min-per-section", type=int, default=5,
                   help="minimum TLS in a section to compute its own correlation")
    p.add_argument("--n-perm", type=int, default=10000)
    p.add_argument("--seed", type=int, default=0)
    args = p.parse_args()

    pqs = sorted((tc.out_root / "gaba_proximity").glob("*.parquet"))
    if not pqs:
        print("No gaba_proximity parquets — run gaba_proximity_array.sh first")
        return
    df = pd.concat([pd.read_parquet(f) for f in pqs], ignore_index=True)
    df = df[df["n_cells_bbox"] >= args.min_cells_bbox]

    x, y = args.exposure, args.outcome
    if x not in df.columns or y not in df.columns:
        print(f"missing column; available: {sorted(df.columns)}")
        return
    d = df[["section", "tls_id", "tls_subtype", "area_um2", x, y]].dropna(subset=[x, y])

    print(f"{len(d)} TLS across {d['section'].nunique()} sections, "
          f"{df['patient_id'].nunique() if 'patient_id' in df else '?'} patients")
    if d["section"].nunique() < 3:
        print("WARNING: fewer than 3 sections — a section effect and a proximity effect "
              "are not separable here. Treat everything below as descriptive.")

    # --- pooled (biased by section structure; shown for comparison only)
    rho_pool, p_pool = stats.spearmanr(d[x], d[y])
    print(f"\npooled            Spearman rho={rho_pool:+.3f}  p={p_pool:.3g}")

    # --- within-section
    per, rho_within = within_section_spearman(d, x, y, args.min_per_section)
    print(f"within-section    combined rho={rho_within:+.3f}  "
          f"({len(per)} sections with >={args.min_per_section} TLS)")
    if not per.empty:
        print(per.sort_values("n", ascending=False).to_string(index=False))

    # --- section-centred, plus size as a nuisance check
    c = d.copy()
    for col in (x, y):
        c[col + "_c"] = c[col] - c.groupby("section")[col].transform("mean")
    rho_c, p_c = stats.spearmanr(c[x + "_c"], c[y + "_c"])
    print(f"\nsection-centred   Spearman rho={rho_c:+.3f}  p={p_c:.3g}")
    rho_area, p_area = stats.spearmanr(c["area_um2"], c[y])
    print(f"size confound     area vs {y}: rho={rho_area:+.3f}  p={p_area:.3g}")

    # --- permutation null: shuffle exposure within section
    rng = np.random.default_rng(args.seed)
    obs = rho_c
    null = np.empty(args.n_perm)
    grp = c.groupby("section").indices
    xc = c[x + "_c"].to_numpy()
    yc = c[y + "_c"].to_numpy()
    for i in range(args.n_perm):
        xp = xc.copy()
        for _, idx in grp.items():
            xp[idx] = rng.permutation(xp[idx])
        null[i] = stats.spearmanr(xp, yc)[0]
    p_perm = float((np.abs(null) >= abs(obs)).mean())
    print(f"permutation       p={p_perm:.4g} (n={args.n_perm}, shuffled within section)")

    # --- maturity stage, if the YOLO pass has run
    if d["tls_subtype"].notna().any():
        print(f"\n{x} by TLS subtype:")
        print(d.groupby("tls_subtype")[x].agg(["count", "median"]).to_string())
        groups = [g[x].to_numpy() for _, g in d.groupby("tls_subtype") if len(g) >= 3]
        if len(groups) >= 2:
            h, p_kw = stats.kruskal(*groups)
            print(f"Kruskal-Wallis across subtypes: H={h:.2f} p={p_kw:.3g}")

    out = tc.out_root / "gaba_proximity_summary.csv"
    d.to_csv(out, index=False)
    print(f"\n-> {out}")


if __name__ == "__main__":
    main()
