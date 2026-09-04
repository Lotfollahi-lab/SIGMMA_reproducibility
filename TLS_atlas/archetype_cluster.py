"""Cluster niches into archetypes, and test that the partition means anything.

Follows TERRA Fig. 6f: L2-normalise each niche's composition vector so Euclidean distance
is cosine similarity, Ward-linkage hierarchical clustering, K chosen by the best silhouette
over K = 3..20 that produces no singleton cluster. Then the two checks they report —
PERMANOVA on Bray-Curtis dissimilarity for whether the partition explains compositional
variance at all, and a per-feature Mann-Whitney with BH correction for what defines each
archetype.

Runs three feature sets side by side, because the point of the density block is only made
by the comparison:

  state     TERRA's features exactly — within-cell-type state fractions
  density   abundance and organisation alone
  both      the proposed feature set

If `both` does not beat `state` on silhouette and on separating known aggregate niches,
the departure from TERRA is not earned and should be dropped.

  python archetype_cluster.py --features archetype/features --out archetype/archetypes
"""
import argparse

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import pdist, squareform
from scipy.stats import mannwhitneyu
from sklearn.metrics import silhouette_score

import tls_common as tc

RNG = np.random.default_rng(0)


def prep(df):
    """Median-fill, z-score, L2-normalise. Rows are niches, columns features."""
    x = df.astype(float)
    x = x.fillna(x.median())                       # after filtering, NaN means unobserved
    x = x.loc[:, x.std() > 0]
    x = (x - x.mean()) / x.std()
    n = np.linalg.norm(x.to_numpy(), axis=1, keepdims=True)
    return pd.DataFrame(x.to_numpy() / np.where(n == 0, 1, n), index=x.index,
                        columns=x.columns)


def choose_k(x, kmin=3, kmax=40):
    """TERRA's rule: best cosine silhouette with no singleton cluster."""
    z = linkage(x.to_numpy(), method="ward")
    rows = []
    for k in range(kmin, min(kmax, len(x) - 1) + 1):
        lab = fcluster(z, k, criterion="maxclust")
        sizes = np.bincount(lab)[1:]
        s = silhouette_score(x.to_numpy(), lab, metric="cosine")
        rows.append(dict(k=k, silhouette=s, smallest=sizes.min(),
                         singleton=bool((sizes == 1).any())))
    scan = pd.DataFrame(rows)
    ok = scan[~scan.singleton]
    if ok.empty:
        raise SystemExit(f"every K produced a singleton cluster:\n{scan}")
    best = int(ok.loc[ok.silhouette.idxmax(), "k"])
    if best == int(ok.k.max()):
        print(f"    !! best K = {best} is the TOP of the scanned range, so the optimum may "
              f"lie beyond it. Raise kmax before trusting this K.")
    return z, best, scan


def permanova(x, labels, n_perm=9999):
    """Pseudo-F on Bray-Curtis, permuted. Returns R^2 and p."""
    # Bray-Curtis wants non-negative; shift the z-scored matrix into the positive orthant.
    v = x.to_numpy() - x.to_numpy().min()
    d = squareform(pdist(v, metric="braycurtis"))
    n = len(d)
    ss_t = (d ** 2).sum() / (2 * n)

    def within(lab):
        s = 0.0
        for g in np.unique(lab):
            i = np.where(lab == g)[0]
            if len(i) > 1:
                s += (d[np.ix_(i, i)] ** 2).sum() / (2 * len(i))
        return s

    a = np.asarray(labels)
    ss_w = within(a)
    k = len(np.unique(a))
    f = ((ss_t - ss_w) / (k - 1)) / (ss_w / (n - k))
    null = np.empty(n_perm)
    for i in range(n_perm):
        p = RNG.permutation(a)
        w = within(p)
        null[i] = ((ss_t - w) / (k - 1)) / (w / (n - k))
    return (ss_t - ss_w) / ss_t, (1 + (null >= f).sum()) / (1 + n_perm), f


def defining_features(raw, labels, q=0.05):
    """One-sided Mann-Whitney per feature per archetype, BH-corrected within archetype."""
    out = []
    for g in sorted(set(labels)):
        i = labels == g
        rows = []
        for c in raw.columns:
            a, b = raw.loc[i, c].dropna(), raw.loc[~i, c].dropna()
            if len(a) < 3 or len(b) < 3:
                continue
            try:
                p = mannwhitneyu(a, b, alternative="greater").pvalue
            except ValueError:
                continue
            rows.append((c, float(a.mean() - b.mean()), p))
        if not rows:
            continue
        r = pd.DataFrame(rows, columns=["feature", "delta", "p"]).sort_values("p")
        r["q"] = (r.p * len(r) / np.arange(1, len(r) + 1)).cummin().clip(upper=1)
        r.insert(0, "archetype", g)
        out.append(r[r.q < q])
    return pd.concat(out) if out else pd.DataFrame(columns=["archetype", "feature"])


def run(name, raw, niches, n_perm, out):
    x = prep(raw)
    z, k, scan = choose_k(x)
    lab = fcluster(z, k, criterion="maxclust")
    sil = silhouette_score(x.to_numpy(), lab, metric="cosine")
    r2, p, f = permanova(x, lab, n_perm)

    res = niches.copy()
    res["archetype"] = lab
    scope = (res.groupby("archetype")
             .agg(niches=("tissue", "size"),
                  tissues=("tissue", "nunique"),
                  top_tissue=("tissue", lambda s: s.value_counts().idxmax()),
                  top_frac=("tissue", lambda s: s.value_counts(normalize=True).max()),
                  cells=("n_cells", "sum")))
    scope["scope"] = np.where(scope.top_frac >= 0.70, "tissue-private", "cross-organ")

    res.to_csv(tc.out_path(f"{out}_{name}_niches.tsv"), sep="\t")
    scope.to_csv(tc.out_path(f"{out}_{name}_archetypes.tsv"), sep="\t")
    scan.to_csv(tc.out_path(f"{out}_{name}_kscan.tsv"), sep="\t", index=False)
    defining_features(raw, lab).to_csv(
        tc.out_path(f"{out}_{name}_features.tsv"), sep="\t", index=False)

    n_cross = int((scope.scope == "cross-organ").sum())
    print(f"\n  [{name}] K={k}  silhouette={sil:.3f}  "
          f"PERMANOVA R2={r2:.3f} p={p:.2g} (F={f:.1f})")
    print(f"  {n_cross} of {k} archetypes cross-organ")
    return dict(features=name, n_features=raw.shape[1], K=k, silhouette=round(sil, 4),
                permanova_R2=round(r2, 4), permanova_p=p, cross_organ=n_cross)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--features", default="archetype/features",
                    help="prefix written by archetype_features.py")
    ap.add_argument("--perm", type=int, default=9999)
    ap.add_argument("--out", default="archetype/archetypes")
    a = ap.parse_args()

    rd = lambda s: pd.read_csv(tc.resolve(f"{a.features}_{s}.tsv"), sep="\t",
                               index_col=0, header=[0, 1] if s == "state" else 0)
    state, dens, niches = rd("state"), rd("density"), rd("niches")
    state.columns = [f"state|{c[0]}|{c[1]}" for c in state.columns]
    # counts are provenance, not features; frac_unassignable stays, as a niche made
    # mostly of unlabelled cells should be able to cluster apart on that fact
    dens = dens.drop(columns=["n_cells", "n_assignable"], errors="ignore")
    dens.columns = [f"dens|{c}" for c in dens.columns]
    print(f"  {len(niches):,} niches · {state.shape[1]} state features · "
          f"{dens.shape[1]} density features")

    summary = [run(n, df, niches, a.perm, a.out) for n, df in
               [("state", state), ("density", dens),
                ("both", state.join(dens))]]
    s = pd.DataFrame(summary)
    s.to_csv(tc.out_path(f"{a.out}_comparison.tsv"), sep="\t", index=False)
    print("\n" + s.to_string(index=False))
    print("\n  `both` must beat `state` for the density block to be earned.")


if __name__ == "__main__":
    main()
