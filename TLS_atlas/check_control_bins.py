"""Does score_genes' equal-per-group control sampling actually bias the score?

scanpy draws up to `ctrl_size` genes from every abundance group that holds a marker,
regardless of how many markers that group holds. So if most markers sit in one group,
the marker average is dominated by that abundance range while the control average
weights all occupied groups equally — the subtraction is only approximately matched.

This measures the mismatch on a real section, and compares the standard score against a
proportionally-weighted alternative. If they correlate ~1.0, the quirk is cosmetic and
scanpy's default should be kept for comparability. If they diverge, it is worth a flag.

  python check_control_bins.py --section CV1_KID_0_FT_2 --tissue renal_cell_carcinoma
"""
import argparse

import numpy as np
import pandas as pd

import tls_common as tc


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--section", required=True)
    p.add_argument("--tissue", required=True)
    p.add_argument("--signature", default="lymphoid", choices=["lymphoid", "tls"])
    p.add_argument("--n-bins", type=int, default=25)      # scanpy defaults
    p.add_argument("--ctrl-size", type=int, default=50)
    p.add_argument("--seed", type=int, default=0)
    args = p.parse_args()

    corpus = tc.load_corpus()
    cands = {args.section, args.section.replace("_", "-"), args.section.replace("-", "_")}
    row = corpus[corpus["sample_name"].isin(cands)]
    if row.empty:
        raise SystemExit(f"{args.section} not in corpus_sections.csv")
    row = row.iloc[0]
    xy, names, X = tc.read_spatial(row["spatial_h5"])
    G, N = len(names), X.shape[0]
    markers = [g for g in tc.load_tls_signature(args.signature) if g in set(names)]
    print(f"{row['sample_name']}: {N:,} cells x {G:,} genes · "
          f"{len(markers)} of the {args.signature} markers present\n")

    # scanpy's binning, on log1p means
    mu = pd.Series(np.asarray(X.mean(axis=0)).ravel(), index=names)
    n_items = int(np.round(G / (args.n_bins - 1)))
    cut = (mu.rank(method="min") // n_items).astype(int)

    occupied = sorted(cut[markers].unique())
    rng = np.random.default_rng(args.seed)
    ctrl_by_group, marker_by_group = {}, {}
    for b in occupied:
        pool = cut.index[cut == b]
        take = rng.choice(pool, args.ctrl_size, replace=False) if len(pool) > args.ctrl_size else pool
        ctrl_by_group[b] = [g for g in take if g not in set(markers)]
        marker_by_group[b] = [g for g in markers if cut[g] == b]

    print(f"{'group':>6} {'mean log1p':>11} {'markers':>8} {'share':>7} {'ctrl':>6} {'share':>7}   markers")
    n_ctrl = sum(len(v) for v in ctrl_by_group.values())
    rows = []
    for b in occupied:
        mk, ct = marker_by_group[b], ctrl_by_group[b]
        w_m, w_c = len(mk) / len(markers), len(ct) / n_ctrl
        rows.append((b, w_m, w_c))
        print(f"{b:>6} {mu[mk].mean():>11.4f} {len(mk):>8} {w_m:>6.0%} {len(ct):>6} {w_c:>6.0%}   "
              + ", ".join(mk))
    worst = max(abs(a - c) for _, a, c in rows)
    print(f"\ncontrol set: {n_ctrl} genes across {len(occupied)} groups")
    print(f"largest share mismatch between markers and controls: {worst:.0%}")

    # standard score vs proportionally weighted control
    idx = {g: i for i, g in enumerate(names)}
    def colmean(gs):
        return np.asarray(X[:, [idx[g] for g in gs]].mean(axis=1)).ravel()

    sig = colmean(markers)
    all_ctrl = [g for v in ctrl_by_group.values() for g in v]
    std = sig - colmean(all_ctrl)
    prop = sig - sum((len(marker_by_group[b]) / len(markers)) * colmean(ctrl_by_group[b])
                     for b in occupied if ctrl_by_group[b])

    r = float(np.corrcoef(std, prop)[0, 1])
    print(f"\nscore, scanpy default : mean {std.mean():+.4f}  sd {std.std():.4f}")
    print(f"score, proportional   : mean {prop.mean():+.4f}  sd {prop.std():.4f}")
    print(f"Pearson r between them: {r:.4f}")
    print("\n" + ("=> cosmetic. Keep scanpy's default for comparability."
                  if r > 0.99 else
                  "=> they diverge. A proportional weighting is worth adding behind a flag."))


if __name__ == "__main__":
    main()
