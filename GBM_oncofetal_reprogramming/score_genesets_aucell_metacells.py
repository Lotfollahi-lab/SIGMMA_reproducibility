#!/usr/bin/env python
"""Build metacells inside grouping-variable blocks, then score them with decoupler's AUCell.

Dataset-independent: --h5ad and --group-keys say everything about the input, plus
--latent-key when the file already carries an embedding. Settings used per dataset
(the LSF wrapper bsub_score_genesets_aucell_metacells_wem.sh in this repository is one
example of how to submit a run):

  wrapper   h5ad                        cells       genes  --group-keys      --latent-key
  wem       adata_niches_broad.h5ad     4,401,810    5001  sample +          X_scvi      (10d)
                                                            niche + annot
  gbm460    glioblastoma_460.h5ad       4,537,769     460  section (15)      nemo_latent (384d)
  gbm5001   glioblastoma_5001.h5ad      1,837,294    5001  section (4)       nemo_latent (384d)
  rcc       renal_cell_carcinoma.h5ad   4,543,275    5001  section (54)      nemo_latent (384d)

Why metacells: AUCell asks how many set genes land in a cell's top ``n_up`` ranks, where
n_up defaults to 5% of the panel. Single cells detect too few genes to fill that window --
26.6% of WEM cells and 49.8% of RCC cells detect fewer genes than n_up -- so the window
gets padded with zero-count genes whose order is decided by position in var_names
(decoupler ranks with scipy.stats.rankdata(method="ordinal"), which breaks ties by gene
order, not randomly). Pooling ~20 cells fills the window with real signal.

Pipeline
--------
1. Group cells by ``--group-keys``. Keep the batch variable (sample/section) in the key:
   without it, metacells would average across sections and confound batch with biology.
2. Within each group, split cells into round(n/k) metacells by recursive cuts along the
   widest axis of a latent space (a KD-tree leaf partition), so metacells stay locally
   coherent instead of every pool collapsing to the group centroid. The latent comes from
   ``--latent-key``, or failing that from the counts:
   ``sc.pp.normalize_total(target_sum=1e4)`` -> ``sc.pp.log1p`` -> ``sc.pp.pca``.
3. Sum RAW COUNTS per metacell -- the correct pooling for count data. AUCell's ranks are
   library-size invariant, so no normalisation is applied to what gets scored; the
   normalisation above only ever shapes the partition.
4. Run AUCell on the pooled profiles, streaming in chunks.

Pooling always follows the latent space, never a shuffle. That matters most for the
section-only datasets (gbm460/gbm5001/rcc), where a group is a whole section containing
every cell type: random pools there would average unrelated cell types into one profile.
Measured on rcc, KD-tree pools reach a within-metacell radius of 29-34% of the overall
radius (mean distance of all cells to their centroid; see ``coherence``) against a 26%
floor set by true 20-nearest-neighbour pools, while random pools sit at 97%. The upside
of grouping on section alone is that those metacells carry no biological label beyond the
section, so unlike the wem grouping they *can* be used to look for structure across cell
states.

AUCell is non-linear, so AUCell(pooled counts) != mean(per-cell AUCell): the pooled score
asks "is this pathway ranked high in this pool", a per-cell mean retains "what fraction of
cells are active". Neither supersedes the other.

Usage
-----
  ./bsub_score_genesets_aucell_metacells_wem.sh [extra args]   # submit on an LSF cluster

  PY=python                                                     # or run it directly
  $PY score_genesets_aucell_metacells.py \
      --h5ad renal_cell_carcinoma.h5ad --group-keys section --latent-key nemo_latent
  $PY score_genesets_aucell_metacells.py \
      --h5ad adata_niches_broad.h5ad --latent-key X_scvi \
      --group-keys sample final_niche_labels_broad Annotation_broad
  $PY score_genesets_aucell_metacells.py \
      --h5ad other.h5ad --group-keys section    # no embedding: PCA computed from counts

Peak memory is the larger of the latent array (n_cells * latent_dims * 4 bytes; ~7 GB for
a 384-d latent over 4.5M cells, freed after assignment) and the pooled counts plus scores
(n_metacells * (n_genes + n_sets) * 4 bytes; ~7.6 GB for rcc at k=20). 32 GB is ample.

Gene sets
---------
MSigDB v2026.1 Hallmark (h.all) and C2 canonical pathways (c2.cp), human symbols, in
MSigDB's JSON format (https://www.gsea-msigdb.org/gsea/msigdb). Place the two
``*.json.txt`` files next to this script or pass their paths with --gmt-json.

Outputs
-------
  <out>.h5ad                 metacells x gene sets AUCell scores; obs = metacell metadata,
                             obsm = per-metacell means of spatial / X_umap / latent,
                             uns["aucell_metacell"] = run parameters
  <out>_counts.h5ad          pooled raw counts per metacell (cache, see --counts-out)
  <out>_cell_map.parquet     cell -> metacell membership
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import anndata as ad
import decoupler as dc
import h5py
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from anndata.io import read_elem

HERE = Path(__file__).resolve().parent

# Per-cell coordinates averaged over each metacell, for plotting/clustering the results.
# Filtered to what the file actually has; the latent key is appended automatically.
MEAN_OBSM = ["spatial", "X_umap"]


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument("--h5ad", type=Path, required=True, help="Input .h5ad with raw counts in X.")
    p.add_argument(
        "--group-keys",
        nargs="+",
        required=True,
        help="obs columns defining the blocks metacells are built inside. Keep the batch "
        "variable (sample/section) in the key.",
    )
    p.add_argument(
        "--latent-key",
        default=None,
        help="obsm embedding used to partition each group. If omitted, one is computed from "
        "the counts: sc.pp.normalize_total(target_sum=1e4) -> sc.pp.log1p -> sc.pp.pca.",
    )
    p.add_argument(
        "--latent-dims",
        type=int,
        default=50,
        help="Dimensions used for partitioning (default 50). With --latent-key, PCA-reduces "
        "the embedding to this many dims (0 = use it as-is); this only affects assignment, "
        "as the mean embedding stored in obsm is always the original. Without --latent-key "
        "it is the number of PCs computed from the counts. For the 384-d nemo_latent the "
        "reduction makes the partition ~7x faster and marginally tighter; 50 PCs hold ~97%% "
        "of its variance.",
    )
    p.add_argument(
        "--pca-fit-cells",
        type=int,
        default=200_000,
        help="Cells subsampled to fit the PCA when it is computed from counts (default "
        "200k). All cells are then projected; the fit only has to pin down the axes.",
    )
    p.add_argument(
        "--gmt-json",
        type=Path,
        nargs="+",
        default=[HERE / "h.all.v2026.1.Hs.json.txt", HERE / "c2.cp.v2026.1.Hs.json.txt"],
    )
    p.add_argument(
        "-o", "--out", type=Path, default=None, help="Default: <h5ad stem>_aucell_metacells.h5ad"
    )
    p.add_argument(
        "--counts-out",
        type=Path,
        default=None,
        help="Pooled metacell counts (default <out stem>_counts.h5ad). Reused on a re-run "
        "so only the AUCell step repeats.",
    )
    p.add_argument("--layer", default=None, help="Layer to pool. Default None = use .X.")
    p.add_argument(
        "--k", type=int, default=20, help="Target cells per metacell (default 20)."
    )
    p.add_argument(
        "--min-cells",
        type=int,
        default=20,
        help="Drop whole groups with fewer than this many cells (default 20).",
    )
    p.add_argument(
        "--min-metacell-cells",
        type=int,
        default=10,
        help="Drop individual metacells below this size (default 10).",
    )
    p.add_argument(
        "--min-genes",
        type=int,
        default=5,
        help="Drop gene sets with fewer than this many genes present in the panel (default 5, "
        "matching decoupler's tmin default). Yields 3399 sets on a 5001-gene panel but only "
        "773 on the 460-gene panel.",
    )
    p.add_argument(
        "--n-up",
        type=int,
        default=None,
        help="AUCell rank cutoff. Default None = ceil(0.05 * n_genes), i.e. 251 for a "
        "5001-gene panel and 23 for the 460-gene panel.",
    )
    p.add_argument("--chunk-size", type=int, default=20_000, help="Cells/metacells per chunk.")
    p.add_argument("--limit-groups", type=int, default=None, help="Use only the first N groups.")
    p.add_argument(
        "--limit-cells",
        type=int,
        default=None,
        help="Use only the first N cells (smoke tests; the section presets have few groups).",
    )
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--restart", action="store_true", help="Recompute pooled counts and scores.")

    args = p.parse_args()
    if args.out is None:
        args.out = HERE / f"{args.h5ad.stem}_aucell_metacells.h5ad"
    if args.counts_out is None:
        args.counts_out = args.out.with_name(f"{args.out.stem}_counts.h5ad")
    return args


# --------------------------------------------------------------------------------------
# gene sets
# --------------------------------------------------------------------------------------
def build_net(json_paths: list[Path], panel_genes: np.ndarray, min_genes: int) -> pd.DataFrame:
    panel = set(panel_genes.tolist())
    records: list[tuple[str, str]] = []
    n_total = 0
    for path in json_paths:
        with open(path) as fh:
            sets = json.load(fh)
        n_total += len(sets)
        for name, entry in sets.items():
            records.extend((name, g) for g in set(entry["geneSymbols"]) & panel)
        print(f"  {path.name}: {len(sets)} sets")

    net = pd.DataFrame(records, columns=["source", "target"]).drop_duplicates()
    n_overlap = net["source"].nunique()
    counts = net.groupby("source")["target"].size()
    net = net[net["source"].isin(counts[counts >= min_genes].index)].reset_index(drop=True)
    kept = net.groupby("source")["target"].size()
    print(
        f"  {n_total} sets total -> {n_overlap} with >=1 panel gene "
        f"-> {net['source'].nunique()} with >={min_genes} (median {int(kept.median())} genes)"
    )
    if net.empty:
        raise SystemExit("No gene set survived filtering -- check gene-symbol naming.")
    return net


# --------------------------------------------------------------------------------------
# metacell assignment
# --------------------------------------------------------------------------------------
def kdtree_leaves(idx: np.ndarray, latent: np.ndarray, k: int) -> list[np.ndarray]:
    """Split `idx` into round(n/k) parts by recursive cuts along the widest latent axis.

    Each step splits the current block along its highest-variance latent dimension, at the
    quantile giving the two halves their share of the remaining leaf budget -- so the leaf
    count is exactly round(n/k) and leaf sizes stay tight around k.

    Cost is O(n * d * log(n/k)) per group for a d-dimensional latent. Full k-means with
    n/k clusters would instead be O(n * n/k) per iteration, which is intractable for the
    largest groups here (one rcc section reaches 252k cells, one gbm460 section 680k).
    """
    leaves: list[np.ndarray] = []
    stack = [(idx, max(1, round(idx.size / k)))]
    while stack:
        cur, budget = stack.pop()
        if budget <= 1 or cur.size < 2:
            leaves.append(cur)
            continue
        left_budget = budget // 2
        cut = min(max(round(cur.size * left_budget / budget), 1), cur.size - 1)
        block = latent[cur]
        dim = int(np.argmax(block.var(axis=0)))
        order = np.argpartition(block[:, dim], cut)
        stack.append((cur[order[:cut]], left_budget))
        stack.append((cur[order[cut:]], budget - left_budget))
    return leaves


def normalize_log(counts: sp.csr_matrix, var_names: np.ndarray) -> sp.csr_matrix:
    """sc.pp.normalize_total(target_sum=1e4) then sc.pp.log1p, on a chunk of raw counts."""
    tmp = ad.AnnData(X=counts, var=pd.DataFrame(index=pd.Index(var_names, name=None)))
    sc.pp.normalize_total(tmp, target_sum=1e4)
    sc.pp.log1p(tmp)
    return tmp.X


def latent_from_counts(
    src: h5py.File, x_key: str, var_names: np.ndarray, n_obs: int, args: argparse.Namespace
) -> np.ndarray:
    """Compute a partitioning embedding from the counts when no obsm embedding is given.

    normalize_total(1e4) -> log1p -> PCA, i.e. the standard scanpy route. The PCA is fitted
    on a subsample and then applied to every cell, so the full normalised matrix is never
    held in memory (it would be ~14 GB for the 5001-gene datasets). Fitting on a subsample
    is ample here: the PCs only have to define the geometry the KD-tree splits along.

    Costs two extra sequential passes over X (one to gather the fit rows, one to project),
    on top of the pooling pass. Prefer --latent-key when the file already has an embedding:
    on rcc, nemo_latent yields tighter metacells than these PCs (29% vs 39% radius).
    """
    n_dims = args.latent_dims or 50
    n_fit = min(args.pca_fit_cells, n_obs)
    rng = np.random.default_rng(args.seed)
    fit_rows = np.sort(rng.choice(n_obs, n_fit, replace=False))

    # gather the fit subsample by streaming, so scattered rows cost one sequential pass
    parts = []
    for start in range(0, n_obs, args.chunk_size):
        stop = min(start + args.chunk_size, n_obs)
        local = fit_rows[(fit_rows >= start) & (fit_rows < stop)] - start
        if local.size:
            parts.append(read_csr_chunk(src, x_key, start, stop, var_names.size)[local])
    fit_mat = normalize_log(sp.vstack(parts, format="csr"), var_names)

    _, components, var_ratio, _ = sc.pp.pca(
        fit_mat, n_comps=n_dims, random_state=args.seed, dtype="float32", return_info=True
    )
    # sc.pp.pca zero-centres, so reproduce its projection as (X - mean) @ components.T
    mean = np.asarray(fit_mat.mean(axis=0)).ravel().astype(np.float32)
    offset = mean @ components.T
    del fit_mat, parts

    latent = np.empty((n_obs, n_dims), dtype=np.float32)
    for start in range(0, n_obs, args.chunk_size):
        stop = min(start + args.chunk_size, n_obs)
        chunk = normalize_log(read_csr_chunk(src, x_key, start, stop, var_names.size), var_names)
        latent[start:stop] = chunk @ components.T - offset
    print(
        f"  latent: normalize_total(1e4) -> log1p -> {n_dims} PCs, fitted on {n_fit:,} cells "
        f"({100 * var_ratio.sum():.1f}% of variance)"
    )
    return latent


def load_latent(src: h5py.File, key: str, n_obs: int, n_dims: int, seed: int) -> np.ndarray:
    """Read an obsm embedding for partitioning, optionally PCA-reduced.

    A KD-tree makes only log2(n/k) cuts, so in a 384-d space all but ~15 dimensions stay
    unconstrained inside a leaf. Projecting onto the leading PCs concentrates the variance
    into the dimensions the splits actually reach, and cuts the per-node variance scan.
    """
    dset = src["obsm"][key]
    raw = dset[:n_obs].astype(np.float32, copy=False)
    if not n_dims or raw.shape[1] <= n_dims:
        return raw

    # chunked=True runs IncrementalPCA, so the latent is never mean-centre copied whole --
    # a full-array solve would transiently double the ~7 GB held here.
    reduced, _, var_ratio, _ = sc.pp.pca(
        raw,
        n_comps=n_dims,
        chunked=True,
        chunk_size=max(100_000, n_dims),
        random_state=seed,
        dtype="float32",
        return_info=True,
    )
    print(
        f"  latent {key}: {raw.shape[1]}d -> {n_dims} PCs "
        f"({100 * var_ratio.sum():.1f}% of variance)"
    )
    del raw
    return np.ascontiguousarray(reduced, dtype=np.float32)


def coherence(latent: np.ndarray, members: list[np.ndarray], seed: int) -> float:
    """Mean within-metacell radius as a fraction of the overall radius (lower = tighter).

    Within: mean distance of a metacell's cells to their centroid, averaged over up to 300
    random metacells. Overall: the same quantity over all cells of all groups.

    Calibration on rcc: random pools score ~97%, this KD-tree ~34%, and true 20-nearest-
    neighbour pools -- the achievable floor for 20-cell pools -- ~26%.
    """
    rng = np.random.default_rng(seed)
    picks = rng.choice(len(members), min(300, len(members)), replace=False)
    within = np.mean(
        [
            np.linalg.norm(latent[members[i]] - latent[members[i]].mean(axis=0), axis=1).mean()
            for i in picks
        ]
    )
    overall = np.linalg.norm(latent - latent.mean(axis=0), axis=1).mean()
    return float(within / overall)


def assign_metacells(
    obs: pd.DataFrame, latent: np.ndarray, args: argparse.Namespace
) -> tuple[np.ndarray, pd.DataFrame, list[np.ndarray]]:
    """-> (per-cell metacell id, metadata per metacell, member cells). id -1 = unassigned."""
    groups = obs.groupby(args.group_keys, observed=True, sort=True).indices
    names = sorted(groups)
    if args.limit_groups:
        names = names[: args.limit_groups]

    mc_id = np.full(len(obs), -1, dtype=np.int32)
    rows: list[dict] = []
    members: list[np.ndarray] = []
    n_small_groups = n_small_cells = n_small_mcs = 0

    for name in names:
        cells = np.sort(groups[name])
        if cells.size < args.min_cells:
            n_small_groups += 1
            n_small_cells += cells.size
            continue
        leaves = kdtree_leaves(cells, latent, args.k)

        # groupby keys are scalars for a single group column, tuples for several
        values = name if isinstance(name, tuple) else (name,)
        for leaf in leaves:
            if leaf.size < args.min_metacell_cells:
                n_small_mcs += 1
                continue
            mc_id[leaf] = len(rows)
            rows.append(
                {
                    "metacell": f"mc{len(rows):07d}",
                    **dict(zip(args.group_keys, values)),
                    "n_cells": leaf.size,
                }
            )
            members.append(np.sort(leaf))

    if not rows:
        raise SystemExit("No metacell survived filtering -- try lowering --min-cells.")
    meta = pd.DataFrame(rows).set_index("metacell")
    sizes = meta["n_cells"].to_numpy()
    print(
        f"  {len(names)} groups -> {len(meta):,} metacells covering "
        f"{int(sizes.sum()):,} cells ({100 * sizes.sum() / len(obs):.1f}%)"
    )
    print(f"  metacell size: min {sizes.min()} | median {int(np.median(sizes))} | max {sizes.max()}")
    print(
        f"  dropped {n_small_groups} groups below --min-cells ({n_small_cells:,} cells) "
        f"and {n_small_mcs} metacells below --min-metacell-cells"
    )
    return mc_id, meta, members


# --------------------------------------------------------------------------------------
# pooling
# --------------------------------------------------------------------------------------
def read_csr_chunk(h5: h5py.File, key: str, start: int, stop: int, n_var: int) -> sp.csr_matrix:
    grp = h5[key]
    indptr = grp["indptr"][start : stop + 1]
    lo, hi = int(indptr[0]), int(indptr[-1])
    return sp.csr_matrix(
        (
            grp["data"][lo:hi].astype(np.float32, copy=False),
            grp["indices"][lo:hi],
            (indptr - lo).astype(np.int64),
        ),
        shape=(stop - start, n_var),
    )


def pool(
    src: h5py.File,
    x_key: str,
    obsm_keys: list[str],
    mc_id: np.ndarray,
    sizes: np.ndarray,
    n_var: int,
    chunk: int,
) -> tuple[np.ndarray, dict[str, np.ndarray]]:
    """One sequential pass: sum raw counts and average each obsm array per metacell.

    Averaging obsm here rather than by indexing per metacell matters -- the latter would
    re-read the whole array from disk once per metacell.
    """
    n_mc, n_obs = sizes.size, mc_id.size
    counts = np.zeros((n_mc, n_var), dtype=np.float32)
    obsm_acc = {k: np.zeros((n_mc, src["obsm"][k].shape[1]), dtype=np.float32) for k in obsm_keys}
    t0 = time.time()

    for start in range(0, n_obs, chunk):
        stop = min(start + chunk, n_obs)
        ids = mc_id[start:stop]
        local = np.flatnonzero(ids >= 0)
        if local.size:
            uniq, inv = np.unique(ids[local], return_inverse=True)
            # Each row of `pick` is one metacell, so product rows are unique and
            # `acc[uniq] +=` needs no scatter-add.
            pick = sp.csr_matrix(
                (np.ones(local.size, dtype=np.float32), (inv, local)),
                shape=(uniq.size, stop - start),
            )
            counts[uniq] += (pick @ read_csr_chunk(src, x_key, start, stop, n_var)).toarray()
            for key, acc in obsm_acc.items():
                acc[uniq] += pick @ src["obsm"][key][start:stop]

        frac = stop / n_obs
        el = time.time() - t0
        print(
            f"  pooling {stop:>9,}/{n_obs:,} ({frac:6.1%})  "
            f"{el / 60:5.1f} min elapsed, ~{el / frac * (1 - frac) / 60:5.1f} min left",
            flush=True,
        )

    means = {f"{k}_mean": acc / sizes[:, None] for k, acc in obsm_acc.items()}
    return counts, means


# --------------------------------------------------------------------------------------
def main() -> None:
    args = parse_args()
    t_start = time.time()

    with h5py.File(args.h5ad, "r") as src:
        var_names = np.asarray(
            [g.decode() if isinstance(g, bytes) else g for g in src["var/_index"][:]]
        )
        x_key = "X" if args.layer is None else f"layers/{args.layer}"
        if x_key not in src:
            raise SystemExit(f"{x_key!r} not found in {args.h5ad}")
        n_obs_total, n_var = (int(v) for v in src[x_key].attrs["shape"])
        n_obs = min(n_obs_total, args.limit_cells or n_obs_total)

        for key in args.group_keys:
            if key not in src["obs"]:
                raise SystemExit(f"obs column {key!r} not found in {args.h5ad}")
        if args.latent_key is not None and args.latent_key not in src["obsm"]:
            raise SystemExit(f"obsm key {args.latent_key!r} not found in {args.h5ad}")
        source = args.latent_key or "PCA of normalize_total(1e4) + log1p"

        print(f"Input : {args.h5ad.name}")
        print(f"        {n_obs_total:,} cells x {n_var:,} genes, using {n_obs:,} cells")
        print(f"        groups: {' x '.join(args.group_keys)} | latent: {source}")

        print("Gene sets:")
        net = build_net(args.gmt_json, var_names, args.min_genes)

        print(f"Metacells (target k={args.k}):")
        obs = pd.DataFrame(
            {k: np.asarray(read_elem(src["obs"][k]))[:n_obs] for k in args.group_keys}
        )
        if args.latent_key is None:
            latent = latent_from_counts(src, x_key, var_names, n_obs, args)
        else:
            latent = load_latent(src, args.latent_key, n_obs, args.latent_dims, args.seed)
        mc_id, meta, members = assign_metacells(obs, latent, args)
        print(f"  within-metacell radius: {100 * coherence(latent, members, args.seed):.0f}% of "
              "overall (random pooling ~97% in any space; 20-NN floor ~26% for rcc/nemo_latent)")
        del latent  # up to ~7 GB for a 384-d latent; not needed past assignment
        n_mc = len(meta)
        sizes = meta["n_cells"].to_numpy()

        obsm_keys = [k for k in MEAN_OBSM if k in src["obsm"]]
        if args.latent_key is not None:
            obsm_keys.append(args.latent_key)

        # ---- pooled counts (the expensive I/O pass; reused across runs) ----------------
        # Only the shape of the cached file is checked. Changing --latent-key,
        # --latent-dims or --seed usually keeps the number of metacells but changes their
        # members, so pass --restart (or a new --counts-out) after changing them.
        if args.counts_out.exists() and not args.restart:
            with h5py.File(args.counts_out, "r") as fh:
                if fh["X"].shape != (n_mc, n_var):
                    raise SystemExit(
                        f"{args.counts_out} has X shape {fh['X'].shape}, expected "
                        f"{(n_mc, n_var)}. Use --restart or a different --counts-out."
                    )
                print(f"Reusing pooled counts from {args.counts_out}")
                pooled = fh["X"][:]
                mean_obsm = {k: fh["obsm"][k][:] for k in fh["obsm"]}
        else:
            print(f"Pooling raw counts from {x_key} (no normalisation -- AUCell uses ranks):")
            pooled, mean_obsm = pool(
                src, x_key, obsm_keys, mc_id, sizes, n_var, args.chunk_size
            )

        obs_names_all = np.asarray(read_elem(src["obs"]["_index"]))[:n_obs]

    meta["total_counts"] = pooled.sum(axis=1)
    meta["n_genes_detected"] = (pooled > 0).sum(axis=1)
    med = int(np.median(meta["n_genes_detected"]))
    print(f"        genes detected per metacell: median {med} of {n_var} ({100 * med / n_var:.0f}%)")

    if not args.counts_out.exists() or args.restart:
        print(f"Writing pooled counts -> {args.counts_out}")
        ad.AnnData(
            X=pooled,
            obs=meta.copy(),
            var=pd.DataFrame(index=pd.Index(var_names, name=None)),
            obsm=mean_obsm,
        ).write_h5ad(args.counts_out)

    # ---- AUCell on the pooled profiles ------------------------------------------------
    # Score a small probe first to learn which gene sets decoupler keeps and in what
    # order, so the output matrix can be preallocated and every chunk checked against it.
    probe = ad.AnnData(
        X=pooled[: min(64, n_mc)], var=pd.DataFrame(index=pd.Index(var_names, name=None))
    )
    dc.mt.aucell(probe, net, tmin=args.min_genes, n_up=args.n_up, empty=False, verbose=True)
    set_names = list(probe.obsm["score_aucell"].columns)
    n_sets = len(set_names)
    del probe

    print(f"Output: {args.out}")
    print(f"        {n_mc:,} metacells x {n_sets:,} gene sets ({n_mc * n_sets * 4 / 1024**3:.2f} GB)")
    scores = np.empty((n_mc, n_sets), dtype=np.float32)
    for start in range(0, n_mc, args.chunk_size):
        stop = min(start + args.chunk_size, n_mc)
        chunk = ad.AnnData(
            X=pooled[start:stop], var=pd.DataFrame(index=pd.Index(var_names, name=None))
        )
        dc.mt.aucell(chunk, net, tmin=args.min_genes, n_up=args.n_up, empty=False, verbose=False)
        got = chunk.obsm["score_aucell"]
        assert list(got.columns) == set_names, "gene-set order changed between chunks"
        scores[start:stop] = got.to_numpy(dtype=np.float32)
        print(f"  scoring {stop:>9,}/{n_mc:,} ({stop / n_mc:6.1%})", flush=True)

    var = pd.DataFrame(
        {
            "n_genes_in_panel": net.groupby("source").size().reindex(set_names).to_numpy(),
            "collection": [n.split("_")[0] for n in set_names],
        },
        index=pd.Index(set_names, name=None),
    )
    out = ad.AnnData(X=scores, obs=meta, var=var, obsm=mean_obsm)
    out.uns["aucell_metacell"] = {
        "source_h5ad": str(args.h5ad),
        "layer": args.layer or "X",
        "gmt_json": [str(p) for p in args.gmt_json],
        "group_keys": list(args.group_keys),
        "latent_key": args.latent_key or "pca(normalize_total_1e4+log1p)",
        "latent_dims": args.latent_dims,
        "k": args.k,
        "min_cells": args.min_cells,
        "min_metacell_cells": args.min_metacell_cells,
        "min_genes": args.min_genes,
        "n_up": args.n_up if args.n_up is not None else int(np.ceil(0.05 * n_var)),
        "seed": args.seed,
        "decoupler_version": dc.__version__,
        "counts_h5ad": str(args.counts_out),
    }
    out.write_h5ad(args.out)

    # cell -> metacell map, so any score can be traced back to its cells
    map_path = args.out.with_name(f"{args.out.stem}_cell_map.parquet")
    flat = np.concatenate(members)
    pd.DataFrame(
        {
            "cell": obs_names_all[flat],
            "metacell": np.repeat(meta.index.to_numpy(), sizes),
        }
    ).to_parquet(map_path, index=False)

    print(f"Done in {(time.time() - t_start) / 60:.1f} min")
    print(f"  scores    -> {args.out}")
    print(f"  counts    -> {args.counts_out}")
    print(f"  cell map  -> {map_path}")


if __name__ == "__main__":
    main()
