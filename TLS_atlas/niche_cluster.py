"""Cluster SIGMMA tile embeddings into niches — stage 3, TERRA's Fig. 6 step 1.

Output: `section, tile_x, tile_y, niche` for every tile of the requested tissues, which is
exactly what `cell_tile_join.py --niches` consumes.

Follows their procedure, with one substitution:

  sketch        importance-weighted subsample per tissue, up to --per-tissue cells, drawn with
                probability proportional to squared distance from the tissue mean (estimated
                by random projection onto 100 Gaussian directions). Keeps rare neighbourhoods
                that uniform sampling loses.
  graph         kNN (k=15) on the sketch, Gaussian kernel with a per-tile adaptive bandwidth
                (sigma = that tile's median neighbour distance), symmetrised by elementwise
                maximum, self-loops removed
  cluster       Leiden across --resolutions
  project       labels transferred to every non-sketch tile by kNN majority vote (k=15)
  choose        THE SUBSTITUTION: TERRA picked the resolution where macrophage niches stop
                splitting into compositionally distinct siblings. We track LYMPHOCYTES.
                Needs --cells, the per-cell tables from cell_tile_join.py, to know where the
                lymphocytes are; without it every resolution is written and the choice is
                deferred.

The joint representation is `image_emb_{scale}` and `st_emb_{scale}` concatenated (D2), which
is what --keys defaults to. Tiles missing from either are dropped, and the count is reported.

Integration is NOT applied here. For one tissue it is unnecessary; for several it is required
(the cross-tissue neighbour fraction is 0.10-0.20 against a 0.755 shuffled null), and
--center-sections applies the per-section mean-centring that was measured to preserve the
lymphoid signal where harmony scattered it.

  # single tissue, no integration needed
  python niche_cluster.py --tissue CTCL --cells archetype/cells_CTCL.parquet \
      --out archetype/niches_CTCL

  # several, mean-centred per section
  python niche_cluster.py --tissue CTCL --tissue renal_cell_carcinoma --center-sections \
      --cells archetype/cells_CTCL.parquet --cells archetype/cells_renal_cell_carcinoma.parquet \
      --out archetype/niches_two
"""
import argparse

import h5py
import numpy as np
import pandas as pd

import tls_common as tc

SEED = 0
K = 15
N_PROJ = 100


def _in(path):
    """Read paths: absolute as given, relative resolved under out_root (then in_root).

    `cell_tile_join.py` writes through `tc.out_path`, so its outputs live under out_root on
    lustre while the code runs from the checkout on NFS. A bare `pd.read_parquet("archetype/
    cells_CTCL.parquet")` therefore looks in the wrong filesystem and fails.
    """
    return str(path) if str(path).startswith("/") else str(tc.resolve(str(path)))



def load_bank(tissue, keys):
    """Every tile of one tissue: section, x_start, y_start, and the concatenated embedding."""
    p = tc.bank_dir / f"{tissue}.h5"
    if not p.exists():
        raise SystemExit(f"no bank for {tissue} at {p}")
    with h5py.File(p, "r") as h:
        have = {k for k in h.keys() if k.endswith(("_micro", "_meso", "_macro"))}
        missing = [k for k in keys if k not in have]
        if missing:
            raise SystemExit(f"{tissue}.h5 lacks {missing}; it has {sorted(have)}")
        sec = np.array([v.decode() if isinstance(v, bytes) else str(v)
                        for v in h["section_id"][:]])
        x = h["x_start"][:].astype(np.int32)
        y = h["y_start"][:].astype(np.int32)
        emb = np.concatenate([h[k][:].astype(np.float32) for k in keys], axis=1)
    print(f"  {tissue}: {len(sec):,} tiles, {emb.shape[1]}d "
          f"({' + '.join(keys)}), {len(set(sec))} sections")
    return pd.DataFrame({"tissue": tissue, "section": sec, "tile_x": x, "tile_y": y}), emb


def sketch(emb, tissue, per_tissue, rng):
    """Importance-weighted subsample: probability proportional to squared distance from mean."""
    idx_all = []
    for t in np.unique(tissue):
        i = np.flatnonzero(tissue == t)
        if len(i) <= per_tissue:
            idx_all.append(i)
            continue
        x = emb[i] - emb[i].mean(0)
        proj = rng.normal(size=(x.shape[1], N_PROJ)).astype(np.float32) / np.sqrt(N_PROJ)
        score = (x @ proj) ** 2
        w = score.sum(1)
        w = w / w.sum() if w.sum() > 0 else np.full(len(i), 1 / len(i))
        idx_all.append(rng.choice(i, size=per_tissue, replace=False, p=w))
        print(f"    sketch {t}: {per_tissue:,} of {len(i):,} tiles")
    return np.sort(np.concatenate(idx_all))


def knn_graph(x):
    """Symmetric weighted kNN graph, Gaussian kernel, per-row adaptive bandwidth."""
    from sklearn.neighbors import NearestNeighbors
    import scipy.sparse as sp
    nn = NearestNeighbors(n_neighbors=K + 1).fit(x)
    d, i = nn.kneighbors(x)
    d, i = d[:, 1:], i[:, 1:]                        # drop self
    sigma = np.median(d, axis=1, keepdims=True)
    sigma[sigma == 0] = 1.0
    w = np.exp(-(d / sigma) ** 2)
    n = len(x)
    rows = np.repeat(np.arange(n), K)
    g = sp.csr_matrix((w.ravel(), (rows, i.ravel())), shape=(n, n))
    g = g.maximum(g.T)
    g.setdiag(0)
    g.eliminate_zeros()
    return g


def leiden(g, resolution):
    import igraph as ig
    import leidenalg
    src, dst = g.nonzero()
    keep = src < dst
    graph = ig.Graph(n=g.shape[0], edges=list(zip(src[keep], dst[keep])), directed=False)
    graph.es["weight"] = np.asarray(g[src[keep], dst[keep]]).ravel().tolist()
    part = leidenalg.find_partition(graph, leidenalg.RBConfigurationVertexPartition,
                                    weights="weight", resolution_parameter=resolution,
                                    seed=SEED)
    return np.asarray(part.membership)


def project(emb, sk_idx, sk_lab):
    """kNN majority vote from sketch tiles onto every tile."""
    from sklearn.neighbors import NearestNeighbors
    nn = NearestNeighbors(n_neighbors=K).fit(emb[sk_idx])
    _, nbr = nn.kneighbors(emb)
    votes = sk_lab[nbr]
    out = np.empty(len(emb), int)
    for r in range(len(votes)):                      # mode without scipy.stats overhead
        v, c = np.unique(votes[r], return_counts=True)
        out[r] = v[c.argmax()]
    return out


def sibling_divergence(emb, parent, child, lymph_per_tile, min_parent, min_child):
    """TERRA's resolution rule, tracking lymphocytes instead of macrophages.

    For every parent niche holding >= min_parent lymphocytes that splits into >= 2 children
    each holding >= min_child, the mean pairwise cosine distance between the children's
    embedding centroids. Averaged over qualifying parents. Rises with resolution and then
    plateaus; the plateau onset is the working resolution, because past it extra resolution
    fragments niches without producing compositionally distinct ones.
    """
    d = pd.DataFrame({"parent": parent, "child": child, "lymph": lymph_per_tile})
    per_parent = []
    for pid, g in d.groupby("parent"):
        if g.lymph.sum() < min_parent:
            continue
        kids = [c for c, gg in g.groupby("child") if gg.lymph.sum() >= min_child]
        if len(kids) < 2:
            continue
        cent = np.stack([emb[(child == c) & (parent == pid)].mean(0) for c in kids])
        cent /= np.linalg.norm(cent, axis=1, keepdims=True) + 1e-12
        cos = 1 - cent @ cent.T
        iu = np.triu_indices(len(kids), 1)
        per_parent.append(cos[iu].mean())
    return (float(np.mean(per_parent)) if per_parent else np.nan), len(per_parent)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tissue", action="append", required=True)
    ap.add_argument("--keys", default="image_emb_macro,st_emb_macro",
                    help="bank datasets to concatenate; D2 says image + ST")
    ap.add_argument("--cells", action="append", default=[],
                    help="per-cell parquet from cell_tile_join.py, for the lymphocyte counts "
                         "the resolution rule needs")
    ap.add_argument("--per-tissue", type=int, default=500_000, help="sketch size per tissue")
    ap.add_argument("--resolutions", default="0.3,1,3,6,10,14,20,26,30")
    ap.add_argument("--center-sections", action="store_true",
                    help="subtract each section's mean embedding before clustering. Required "
                         "for cross-tissue work; pointless for one tissue")
    ap.add_argument("--min-parent-lymph", type=int, default=100)
    ap.add_argument("--min-child-lymph", type=int, default=30)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    keys = [k.strip() for k in a.keys.split(",") if k.strip()]
    rng = np.random.default_rng(SEED)

    metas, embs = [], []
    for t in a.tissue:
        m, e = load_bank(t, keys)
        metas.append(m)
        embs.append(e)
    meta = pd.concat(metas, ignore_index=True)
    emb = np.concatenate(embs, axis=0)
    del embs

    if a.center_sections:
        for s, i in meta.groupby("section", observed=True).indices.items():
            emb[i] -= emb[i].mean(0)
        print(f"  per-section mean-centred over {meta.section.nunique()} sections")
    elif len(a.tissue) > 1:
        print("  !! more than one tissue and no --center-sections. Cross-tissue neighbour "
              "fraction is 0.10-0.20 against a 0.755 null, so niches will largely follow "
              "tissue rather than biology.")

    # lymphocytes per tile, for the resolution rule
    lymph = np.zeros(len(meta), np.int32)
    if a.cells:
        from celltype_map import load_map
        cmap = load_map("docs/CELLTYPE_MAP.tsv").set_index(["tissue", "source_label"])
        parts = [pd.read_parquet(_in(c)) for c in a.cells]
        cells = pd.concat(parts, ignore_index=True)
        cells = cells.join(cmap[["category"]], on=["tissue", "source_label"])
        ly = (cells[cells.category.isin(["B", "T", "plasma"])]
              .groupby(["section", "tile_x", "tile_y"], observed=True).size()
              .rename("n").reset_index())
        key = meta.merge(ly, on=["section", "tile_x", "tile_y"], how="left")
        lymph = key.n.fillna(0).to_numpy(np.int32)
        print(f"  lymphocytes located on {int((lymph > 0).sum()):,} of {len(meta):,} tiles "
              f"({lymph.sum():,} cells)")
    else:
        print("  no --cells: the resolution rule cannot run, every resolution is written")

    sk = sketch(emb, meta.tissue.to_numpy(), a.per_tissue, rng)
    print(f"  sketch {len(sk):,} tiles -> kNN graph (k={K})")
    g = knn_graph(emb[sk])

    res = [float(r) for r in a.resolutions.split(",")]
    labels, scan = {}, []
    prev = None
    for r in res:
        sl = leiden(g, r)
        full = project(emb, sk, sl)
        labels[r] = full
        row = dict(resolution=r, n_niches=len(np.unique(full)))
        if prev is not None and a.cells:
            div, n = sibling_divergence(emb, prev, full, lymph,
                                        a.min_parent_lymph, a.min_child_lymph)
            row.update(sibling_divergence=div, qualifying_parents=n)
        scan.append(row)
        print(f"    resolution {r:>5}: {row['n_niches']:>4} niches"
              + (f", sibling divergence {row.get('sibling_divergence', float('nan')):.4f} "
                 f"over {row.get('qualifying_parents', 0)} parents"
                 if "sibling_divergence" in row else ""))
        prev = full

    scan = pd.DataFrame(scan)
    scan.to_csv(tc.out_path(f"{a.out}_resolution_scan.tsv"), sep="\t", index=False)

    for r, lab in labels.items():
        out = meta.copy()
        out["niche"] = [f"r{r}_{i}" for i in lab]
        out.to_parquet(tc.out_path(f"{a.out}_r{r}.parquet"), index=False)
    print(f"\n  wrote {len(labels)} niche tables and the resolution scan under "
          f"{tc.out_path(a.out + '_resolution_scan.tsv').parent}")
    print("  Pick the resolution at the ONSET of the sibling-divergence plateau, not the "
          "maximum, then re-run cell_tile_join.py --niches with that table.")


if __name__ == "__main__":
    main()
