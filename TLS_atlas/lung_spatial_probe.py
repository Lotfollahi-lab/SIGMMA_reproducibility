"""Are Duy's lung cells the same physical section as ours, or a serial section?

Decisive because it decides whether a spatial join is meaningful. Same section, different
segmentation -> nearly every cell has a partner within a few microns. Different serial
sections -> the tissue outline may overlap but individual cells will not correspond, and the
nearest-neighbour distances stay large.
"""
import h5py, numpy as np, csv
from scipy.spatial import cKDTree

DUY = "/nfs/pam_01/team348/dp26/Xenium_Lung_PA/xeniums_merged_02Oct25_umap_leiden.h5ad"
PAIRS = [("TB16_0266_RLL_Q-S6", "TB16_0266_RLL_Q"),
         ("TB16_0507_LLL_G-S7", "TB16_0507_LLL_G")]

corpus = {r["sample_name"]: r["spatial_h5"] for r in
          csv.DictReader(open("/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/corpus_sections_all.csv"))
          if r["tissue"] == "lung"}

with h5py.File(DUY, "r") as f:
    sid = f["obs"]["sample_id"]
    cats = [c.decode() if isinstance(c, bytes) else str(c) for c in sid["categories"][:]]
    codes = sid["codes"][:]
    XY = f["obsm"]["spatial"]
    for ours_name, duy_name in PAIRS:
        if duy_name not in cats:
            print(f"{duy_name}: not in Duy's object"); continue
        m = codes == cats.index(duy_name)
        idx = np.where(m)[0]
        d_xy = XY[idx.min():idx.max() + 1][m[idx.min():idx.max() + 1]]
        with h5py.File(corpus[ours_name], "r") as g:
            o_xy = g["obsm"]["spatial"][:]
        print(f"\n=== {ours_name}  vs  {duy_name}")
        print(f"  ours {len(o_xy):>8,} cells   x [{o_xy[:,0].min():8.0f},{o_xy[:,0].max():8.0f}] "
              f"y [{o_xy[:,1].min():8.0f},{o_xy[:,1].max():8.0f}]")
        print(f"  duy  {len(d_xy):>8,} cells   x [{d_xy[:,0].min():8.0f},{d_xy[:,0].max():8.0f}] "
              f"y [{d_xy[:,1].min():8.0f},{d_xy[:,1].max():8.0f}]")
        sub = o_xy[np.random.default_rng(0).choice(len(o_xy), min(50000, len(o_xy)), replace=False)]
        dist, _ = cKDTree(d_xy).query(sub, k=1)
        for t in (1, 2, 5, 10):
            print(f"    within {t:>2} um: {100*(dist <= t).mean():5.1f}%")
        print(f"    median NN distance: {np.median(dist):.2f} um")
