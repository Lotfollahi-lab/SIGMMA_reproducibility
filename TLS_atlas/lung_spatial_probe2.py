"""Test the scale hypothesis: our coordinates appear to be ~2x Duy's, plus an offset.

If true, scaling ours by 0.5 and aligning the bounding boxes should collapse the
nearest-neighbour distances from millimetres to microns.
"""
import h5py, numpy as np, csv
from scipy.spatial import cKDTree

DUY = "/nfs/pam_01/team348/dp26/Xenium_Lung_PA/xeniums_merged_02Oct25_umap_leiden.h5ad"
PAIRS = [("TB16_0266_RLL_Q-S6", "TB16_0266_RLL_Q"),
         ("TB16_0507_LLL_G-S7", "TB16_0507_LLL_G")]
corpus = {r["sample_name"]: r["spatial_h5"] for r in
          csv.DictReader(open("/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/corpus_sections_all.csv"))
          if r["tissue"] == "lung"}
rng = np.random.default_rng(0)

with h5py.File(DUY, "r") as f:
    sid = f["obs"]["sample_id"]
    cats = [c.decode() if isinstance(c, bytes) else str(c) for c in sid["categories"][:]]
    codes = sid["codes"][:]
    XY = f["obsm"]["spatial"]
    for ours_name, duy_name in PAIRS:
        m = codes == cats.index(duy_name)
        idx = np.where(m)[0]
        d_xy = XY[idx.min():idx.max() + 1][m[idx.min():idx.max() + 1]]
        with h5py.File(corpus[ours_name], "r") as g:
            o_xy = g["obsm"]["spatial"][:]
        print(f"\n=== {ours_name}")
        for s in (0.5, 1.0, 2.0):
            o = o_xy * s
            # align by bounding-box minimum, which is exact if the frames differ by a shift
            o = o - o.min(axis=0) + d_xy.min(axis=0)
            sub = o[rng.choice(len(o), min(30000, len(o)), replace=False)]
            dist, _ = cKDTree(d_xy).query(sub, k=1)
            w = [100 * (dist <= t).mean() for t in (1, 2, 5)]
            print(f"  scale {s:<4} -> within 1um {w[0]:5.1f}%  2um {w[1]:5.1f}%  "
                  f"5um {w[2]:5.1f}%  median {np.median(dist):8.2f} um")
