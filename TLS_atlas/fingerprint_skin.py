"""Are am74's 2.27M unnamed `skin` cells our skin, our CTCL, or neither?

No metadata answers this: the sources are `adata_batchN`, donor_id is a single wrong value.
So use the data. Any monotone transform (log1p, normalisation) preserves WHICH genes are
non-zero in a cell. The set of expressed genes is therefore a fingerprint that survives
am74's log1pnorm storage, and can be compared with our raw-count objects.

Restricted to genes shared by all three objects, and to cells expressing enough genes that a
collision is implausible. Reports collision rate within each object so the match rate can be
read against its own noise floor.
"""
from __future__ import annotations
import h5py, numpy as np, glob, hashlib, collections, sys

AM74 = sorted(glob.glob("/lustre/scratch126/cellgen/lotfollahi/am74/"
                        "merged_expression_from_corpus110m_commongenes/shard_*.h5ad"))
OURS = {
    "our_skin": ("/lustre/scratch126/cellgen/lotfollahi/mm58/gplearner_reproducibility/"
                 "05_gpfinder/skin/data/adata_xenium.h5ad", "counts"),
    "our_CTCL": ("/lustre/scratch126/cellgen/lotfollahi/ss69/"
                 "mf_xe_v2_20260825_3d675be33d.h5ad", "counts"),
}
MIN_GENES = 40          # below this, two different cells can plausibly share a gene set
CHUNK = 200_000


def _s(x): return x.decode() if isinstance(x, bytes) else str(x)


def genes_of(f):
    v = f["var"]; k = _s(v.attrs.get("_index", "_index"))
    if k not in v: k = "gene_name" if "gene_name" in v else list(v)[0]
    return np.array([_s(g) for g in v[k][:]], dtype=object)


def hashes(grp, gene_pos, n_var, rows=None, chunk=CHUNK):
    """blake2b of the sorted common-gene ids expressed in each cell."""
    out, keep = [], []
    n = grp["indptr"].shape[0] - 1
    for a in range(0, n, chunk):
        b = min(a + chunk, n)
        ip = grp["indptr"][a:b + 1]
        idx = grp["indices"][int(ip[0]):int(ip[-1])]
        off = ip - int(ip[0])
        for i in range(b - a):
            if rows is not None and not rows[a + i]:
                continue
            g = gene_pos[idx[off[i]:off[i + 1]]]
            g = np.sort(g[g >= 0])
            if len(g) < MIN_GENES:
                continue
            out.append(hashlib.blake2b(g.astype(np.int32).tobytes(), digest_size=8).digest())
            keep.append(a + i)
    return out, keep


def main():
    # ---- genes common to all three
    common = None
    with h5py.File(AM74[0], "r") as f:
        common = set(genes_of(f).tolist())
    for _, (p, _l) in OURS.items():
        with h5py.File(p, "r") as f:
            common &= set(genes_of(f).tolist())
    common = sorted(common)
    pos = {g: i for i, g in enumerate(common)}
    print(f"genes common to all three objects: {len(common):,}", flush=True)

    # ---- am74 skin cells
    am = []
    for p in AM74:
        with h5py.File(p, "r") as f:
            o = f["obs"]
            tnode = o["tissue"]
            cats = [_s(c) for c in tnode["categories"][:]]
            if "skin" not in cats:
                continue
            m = tnode["codes"][:] == cats.index("skin")
            if not m.any():
                continue
            gp = np.array([pos.get(g, -1) for g in genes_of(f)], dtype=np.int32)
            h, _ = hashes(f["X"], gp, len(gp), rows=m)
            am += h
            print(f"  {p.split('/')[-1]}: {int(m.sum()):,} skin cells -> {len(h):,} hashed",
                  flush=True)
    am_set = collections.Counter(am)
    print(f"am74 skin: {len(am):,} hashed, {len(am_set):,} distinct "
          f"({100*(1-len(am_set)/max(len(am),1)):.2f}% internal collision)", flush=True)

    # ---- ours
    for tag, (p, lay) in OURS.items():
        with h5py.File(p, "r") as f:
            gp = np.array([pos.get(g, -1) for g in genes_of(f)], dtype=np.int32)
            grp = f["layers"][lay] if lay in f.get("layers", {}) else f["X"]
            h, _ = hashes(grp, gp, len(gp))
        hs = set(h)
        inter = sum(v for k, v in am_set.items() if k in hs)
        print(f"{tag}: {len(h):,} hashed, {len(hs):,} distinct "
              f"({100*(1-len(hs)/max(len(h),1)):.2f}% internal collision)", flush=True)
        print(f"   ==> am74 skin cells matching {tag}: {inter:,} "
              f"({100*inter/max(len(am),1):.2f}% of am74 skin)", flush=True)


if __name__ == "__main__":
    main()
