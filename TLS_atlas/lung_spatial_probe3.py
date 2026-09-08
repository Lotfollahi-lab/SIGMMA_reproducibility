"""Scale 0.5 is right but corner-alignment leaves 8-12 um. Rotation or mirroring would do
exactly that. Try all 8 dihedral transforms; if the same physical section is present under
any of them, one will give a sharp sub-micron peak. If none does, these are different
physical sections and no registration can join them at cell level.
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

def dihedral(p, k):
    x, y = p[:, 0].copy(), p[:, 1].copy()
    if k & 4:
        x = -x                      # mirror
    r = k & 3
    for _ in range(r):
        x, y = -y, x                # rotate 90
    return np.stack([x, y], axis=1)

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
            o_xy = g["obsm"]["spatial"][:] * 0.5
        tree = cKDTree(d_xy)
        print(f"\n=== {ours_name}")
        best = None
        for k in range(8):
            o = dihedral(o_xy, k)
            o = o - o.min(axis=0) + d_xy.min(axis=0)
            sub = o[rng.choice(len(o), 20000, replace=False)]
            dist, _ = tree.query(sub, k=1)
            w1, w2, med = 100*(dist <= 1).mean(), 100*(dist <= 2).mean(), np.median(dist)
            tag = "mirror+" if k & 4 else ""
            print(f"  {tag}rot{90*(k&3):<3} within 1um {w1:5.1f}%  2um {w2:5.1f}%  median {med:8.2f} um")
            if best is None or w1 > best[1]:
                best = (k, w1, med)
        print(f"  BEST: transform {best[0]}, {best[1]:.1f}% within 1um, median {best[2]:.2f} um")
        print("  -> same physical section" if best[1] > 40 else
              "  -> NOT the same physical section at cell level")
