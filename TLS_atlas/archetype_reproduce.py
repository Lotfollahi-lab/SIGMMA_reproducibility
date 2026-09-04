"""Do the archetypes reproduce in an independent half of the patients?

The test TERRA did NOT do. Their Fig. 6 validates the catalogue with PERMANOVA and a
per-feature Mann-Whitney, both computed on the same features the clustering used, so both
only rule out "the partition is arbitrary". They earned credibility instead by taking 2 of 16
archetypes to external data. That is worth copying, but it leaves one question open that costs
nothing to answer: if you split the patients in half and cluster each half from scratch, do
the same archetypes come back?

An archetype that appears in one half only is a patient, not an archetype.

  split      niches assigned to half A or B by the DONOR of their majority section, so no
             patient contributes to both halves
  cluster    each half independently, same pipeline: median-fill, z-score, L2, Ward, K by
             best cosine silhouette with no singleton
  match      Hungarian assignment on cosine similarity between archetype centroids
  report     per matched pair the cosine similarity, and the share of A's archetypes with a
             partner above --thr

It also gives a FAIR comparison between feature sets, which silhouette cannot. Silhouette
rewards fewer, cleaner dimensions, so our 17 density features would beat the 50 state features
even if the state block carried more biology. Reproducibility across held-out patients has no
such bias: whichever feature set produces archetypes that come back is the better one.

  python archetype_reproduce.py --features archetype/feat_CTCL_r20 \
      --out archetype/repro_CTCL_r20
"""
import argparse
import re

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.optimize import linear_sum_assignment
from sklearn.metrics import silhouette_score

import tls_common as tc

SEED = 0
# Donor is the leading token of a section name: AX10-SKI-..., DG33-SKI-..., CV1-KID-...
DONOR = re.compile(r"^([A-Za-z]+[0-9]*)")


def prep(df):
    x = df.astype(float)
    x = x.fillna(x.median())
    x = x.loc[:, x.std() > 0]
    x = (x - x.mean()) / x.std()
    n = np.linalg.norm(x.to_numpy(), axis=1, keepdims=True)
    return pd.DataFrame(x.to_numpy() / np.where(n == 0, 1, n), index=x.index, columns=x.columns)


def cluster(x, kmin=3, kmax=40):
    z = linkage(x.to_numpy(), method="ward")
    best, best_s = None, -np.inf
    for k in range(kmin, min(kmax, len(x) - 1) + 1):
        lab = fcluster(z, k, criterion="maxclust")
        if (np.bincount(lab)[1:] == 1).any():
            continue
        s = silhouette_score(x.to_numpy(), lab, metric="cosine")
        if s > best_s:
            best, best_s = lab, s
    if best is None:
        raise SystemExit("no K produced a partition without a singleton")
    return best, best_s


def centroids(x, lab):
    c = np.stack([x.to_numpy()[lab == g].mean(0) for g in np.unique(lab)])
    return c / (np.linalg.norm(c, axis=1, keepdims=True) + 1e-12)


def match(ca, cb):
    """Hungarian assignment maximising cosine similarity between centroids."""
    sim = ca @ cb.T
    ra, rb = linear_sum_assignment(-sim)
    return [(int(i), int(j), float(sim[i, j])) for i, j in zip(ra, rb)]


def run(name, raw, donors, thr, rng):
    d = sorted(set(donors))
    rng.shuffle(d)
    half = set(d[: len(d) // 2])
    a_idx = np.array([x in half for x in donors])
    if a_idx.sum() < 10 or (~a_idx).sum() < 10:
        return dict(features=name, note="too few niches per half")

    out = {}
    for tag, sel in (("A", a_idx), ("B", ~a_idx)):
        x = prep(raw[sel])
        lab, sil = cluster(x)
        out[tag] = (x, lab, sil)
    xa, la, sa = out["A"]
    xb, lb, sb = out["B"]

    shared = [c for c in xa.columns if c in xb.columns]
    ca = centroids(xa[shared], la)
    cb = centroids(xb[shared], lb)
    pairs = match(ca, cb)
    sims = np.array([p[2] for p in pairs])
    return dict(features=name,
                niches_A=int(a_idx.sum()), niches_B=int((~a_idx).sum()),
                K_A=len(np.unique(la)), K_B=len(np.unique(lb)),
                sil_A=round(sa, 3), sil_B=round(sb, 3),
                matched=len(pairs),
                median_cosine=round(float(np.median(sims)), 3),
                frac_above_thr=round(float((sims >= thr).mean()), 3),
                pairs=";".join(f"{i}-{j}:{s:.2f}" for i, j, s in pairs))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--features", required=True, help="prefix from archetype_features.py")
    ap.add_argument("--thr", type=float, default=0.6,
                    help="cosine similarity at which two archetypes count as the same")
    ap.add_argument("--repeats", type=int, default=10,
                    help="different random patient splits; one split proves nothing")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    rd = lambda s, h: pd.read_csv(tc.resolve(f"{a.features}_{s}.tsv"), sep="\t",
                                  index_col=0, header=h)
    state = rd("state", [0, 1])
    dens = rd("density", 0).drop(columns=["n_cells", "n_assignable"], errors="ignore")
    niches = rd("niches", 0)
    state.columns = [f"state|{c[0]}|{c[1]}" for c in state.columns]
    dens.columns = [f"dens|{c}" for c in dens.columns]

    # a niche's donor is the donor of the section most of its cells came from; `niches`
    # already carries that section as `tissue`-level provenance, so recover it per niche
    if "section" in niches.columns:
        sec = niches["section"]
    else:
        raise SystemExit(f"{a.features}_niches.tsv has no `section` column; it has "
                         f"{list(niches.columns)}. Re-run archetype_features.py.")
    donors = [DONOR.match(str(s)).group(1) if DONOR.match(str(s)) else "?" for s in sec]
    print(f"  {len(niches)} niches over {len(set(donors))} donors")

    rows = []
    for r in range(a.repeats):
        rng = np.random.default_rng(SEED + r)
        for name, raw in [("state", state), ("density", dens),
                          ("both", state.join(dens))]:
            res = run(name, raw, donors, a.thr, rng)
            res["repeat"] = r
            rows.append(res)
    R = pd.DataFrame(rows)
    p = tc.out_path(f"{a.out}.tsv")
    R.to_csv(p, sep="\t", index=False)

    if "median_cosine" in R:
        summ = (R.groupby("features")[["median_cosine", "frac_above_thr", "K_A", "K_B"]]
                .agg(["median", "min", "max"]))
        print("\n" + summ.to_string())
        print(f"\n  wrote {p}")
        print(f"  Read `frac_above_thr`: the share of half-A archetypes with a partner in "
              f"half B at cosine >= {a.thr}. This is the fair comparison between feature "
              f"sets; silhouette is not, because it rewards fewer dimensions.")
    else:
        print(R.to_string(index=False))


if __name__ == "__main__":
    main()
