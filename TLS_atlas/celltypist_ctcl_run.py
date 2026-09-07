"""Run ONLY the four biologically relevant models on the CTCL object. The minimal rerun.

WHY THIS EXISTS. am74's 49-model results contain no CTCL cells: their `skin` tissue is 56
sections named `adata_batch0..42.h5ad` plus one public 10x sample, and none of our 78 CTCL
sections appear under exact, case-insensitive or donor-prefix matching (job 494392). So the
comparison has nothing to join to, and the only way forward is to annotate the CTCL object
itself.

Four models, not fifty, for the reason in celltypist_config: the rest are tissue-, disease-,
stage- or species-specific and have no business voting on a skin lymphoma.

TWO THINGS THIS BUYS BACK that the existing results cannot give:

  - REAL CONFIDENCE. am74 saved only labels, never the probability matrix, so their outputs
    carry no calibrated uncertainty at all. `annotate` returns it and we keep it.
  - NO 3.8M-CELL RECLUSTERING. `majority_voting` normally runs Leiden over every cell to build
    `over_clustering`, which on 3,789,030 cells is the expensive part by far. The object
    already carries `leiden_9.0_1` with 177 clusters, so we pass that instead.

Run --smoke first. It annotates a single section and prints what came back, which is the cheap
way to find out that a gene panel, a layer or a normalisation assumption is wrong.

  python celltypist_ctcl_run.py --smoke                 # one section
  python celltypist_ctcl_run.py --out celltypist/ctcl   # all 78
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

import celltypist_config as cfg

TARGET_SUM = 1e4          # matches am74's normalisation, so the two are comparable


def wanted_models() -> list[str]:
    return [m for role in ("primary_broad", "primary_fine", "secondary")
            for m in cfg.MODEL_ROLES[role]]


def load_ctcl(path, smoke_section=None, cluster_col=None):
    import anndata as ad
    import scanpy as sc

    print(f"reading {path}")
    a = ad.read_h5ad(path)
    if smoke_section:
        m = a.obs[cfg.CTCL_SAMPLE_COL].astype(str) == smoke_section
        if not m.any():
            raise SystemExit(f"no section {smoke_section!r}; e.g. "
                             f"{list(a.obs[cfg.CTCL_SAMPLE_COL].astype(str).unique()[:3])}")
        a = a[m].copy()
    print(f"  {a.n_obs:,} cells x {a.n_vars:,} genes")

    # CellTypist expects log1p of CPM-like counts. Refuse to guess: if X already looks
    # log-normalised, normalising again would silently produce garbage predictions.
    mx = float(a.X[:1000].max()) if a.n_obs else 0.0
    if mx > 50:
        print(f"  X max in first 1000 cells is {mx:.1f}; treating as raw counts and "
              f"normalising to {TARGET_SUM:g} + log1p")
        sc.pp.normalize_total(a, target_sum=TARGET_SUM)
        sc.pp.log1p(a)
    else:
        print(f"  X max in first 1000 cells is {mx:.2f}; assuming ALREADY log-normalised and "
              f"leaving it alone. Check this if predictions look wrong.")
    return a


def run_models(adata, models_wanted, cluster_col=None):
    """Annotate with each model. Returns {model: DataFrame(labels, confidence)}."""
    import celltypist

    over = None
    if cluster_col and cluster_col in adata.obs:
        over = cluster_col
        print(f"  using existing `{cluster_col}` "
              f"({adata.obs[cluster_col].nunique()} clusters) as over_clustering, "
              f"so no {adata.n_obs:,}-cell Leiden is recomputed")

    out = {}
    for name in models_wanted:
        print(f"\n--- {name}")
        try:
            pred = celltypist.annotate(adata, model=cfg.model_file(name),
                                       majority_voting=over is not None,
                                       over_clustering=over)
        except Exception as e:
            print(f"  !! failed: {str(e)[:160]}")
            continue
        lab = pred.predicted_labels
        df = pd.DataFrame(index=adata.obs_names)
        df[f"{name}__predicted"] = lab["predicted_labels"].values if "predicted_labels" in lab else lab.iloc[:, 0].values
        if "majority_voting" in lab:
            df[f"{name}__majority"] = lab["majority_voting"].values
        # The probability matrix am74 never saved. Max posterior per cell = a real confidence.
        try:
            pm = pred.probability_matrix
            df[f"{name}__prob"] = np.asarray(pm).max(axis=1)
        except Exception:
            df[f"{name}__prob"] = np.nan
            print("  !! no probability matrix returned; confidence will be NaN")
        vc = df[f"{name}__predicted"].value_counts()
        print(f"  {len(vc)} labels; top: " +
              " | ".join(f"{k}:{v:,}" for k, v in vc.head(5).items()))
        out[name] = df
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--ctcl", default=cfg.CTCL_H5AD)
    p.add_argument("--models", default=None, help="comma-separated; default is the four")
    p.add_argument("--cluster", default=None, help="over_clustering column; auto-detected")
    p.add_argument("--smoke", action="store_true",
                   help="one section only, to prove the setup before the full run")
    p.add_argument("--smoke-section", default=None)
    p.add_argument("--out", default=None)
    a = p.parse_args()

    models_wanted = ([m.strip() for m in a.models.split(",")] if a.models else wanted_models())
    print(f"models: {models_wanted}\n")

    section = None
    if a.smoke:
        import h5py
        from celltypist_by_tissue import obs_col
        with h5py.File(a.ctcl, "r") as f:
            sids = pd.Series(obs_col(f["obs"], cfg.CTCL_SAMPLE_COL)).astype(str)
        section = a.smoke_section or sids.value_counts().index[-1]   # smallest section
        print(f"SMOKE RUN on section {section!r}\n")

    adata = load_ctcl(a.ctcl, smoke_section=section)

    from celltypist_compare import find_cluster_col
    cluster = a.cluster or find_cluster_col(adata.obs)
    res = run_models(adata, models_wanted, cluster_col=cluster)
    if not res:
        raise SystemExit("no model produced predictions")

    df = pd.concat(res.values(), axis=1)
    for c in (cfg.CTCL_SAMPLE_COL, cfg.CTCL_CELL_COL, cfg.CTCL_MANUAL_COL, cluster):
        if c and c in adata.obs:
            df[c] = adata.obs[c].astype(str).values
    # The join key is the PAIR: cell_id alone repeats 1,856 times across sections (D35).
    df = df.reset_index().rename(columns={"index": "obs_name"})

    print(f"\n{len(df):,} cells x {df.shape[1]} columns")
    if a.out:
        Path(a.out).parent.mkdir(parents=True, exist_ok=True)
        suffix = "_smoke" if a.smoke else ""
        df.to_parquet(f"{a.out}{suffix}.parquet", index=False)
        print(f"wrote {a.out}{suffix}.parquet")


if __name__ == "__main__":
    main()
