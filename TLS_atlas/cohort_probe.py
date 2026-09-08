"""Inspect every cohort object we might run CellTypist on. obs + var only, never X."""
import h5py, numpy as np, sys, traceback

OBJ = [
 ("CTCL",   "/lustre/scratch126/cellgen/lotfollahi/ss69/mf_xe_v2_20260825_3d675be33d.h5ad", "majority_reference"),
 ("liver",  "/lustre/scratch126/cellgen/lotfollahi/zh4/Liver_analysis/Data/Raw_data_split_QC_scVIfinal_broadscores_overcluster_fixed_L1L2labels_L3final.h5ad", "L3_annot"),
 ("ccRCC",  "/nfs/team361/cl35/Mintflow/adata_st.h5ad", "level_3_cell_type"),
 ("skin",   "/lustre/scratch126/cellgen/lotfollahi/mm58/gplearner_reproducibility/05_gpfinder/skin/data/adata_xenium.h5ad", "lvl5_annotation_new13"),
 ("pancreas","/nfs/team361/so21/data/pancreas/adata_new/fet_pan_atlas.h5ad", None),
]

SEC_HINTS = ("sample_id","section","sample_name","Sample","xenium_id","library_id",
             "sample","section_combined","Xenium_ID","donor_id","batch")
CLU_HINTS = ("leiden","cluster","louvain")

def cats(g, name):
    """Return category names for an obs column without loading codes."""
    n = g[name]
    if isinstance(n, h5py.Group) and "categories" in n:
        c = n["categories"][:]
        return [x.decode() if isinstance(x, bytes) else str(x) for x in c]
    return None

for tag, path, lab in OBJ:
    print("=" * 78)
    print(tag, path)
    try:
        with h5py.File(path, "r") as f:
            obs = f["obs"]; var = f["var"]
            idx = obs.attrs.get("_index", "_index")
            idx = idx.decode() if isinstance(idx, bytes) else idx
            n = obs[idx].shape[0]
            print("  n_obs        :", f"{n:,}")

            vidx = var.attrs.get("_index", "_index")
            vidx = vidx.decode() if isinstance(vidx, bytes) else vidx
            genes = var[vidx][:]
            genes = [g.decode() if isinstance(g, bytes) else str(g) for g in genes]
            print("  n_var        :", f"{len(genes):,}", "| var index key:", vidx)
            print("  gene sample  :", genes[:8])

            print("  layers       :", list(f["layers"].keys()) if "layers" in f else [])
            xg = f["X"]
            xkind = "sparse:" + xg.attrs.get("encoding-type","?") if isinstance(xg, h5py.Group) else "dense"
            print("  X            :", xkind)
            if isinstance(xg, h5py.Group) and "data" in xg:
                d = xg["data"]
                s = d[:200000]
                print("  X sample     : max %.2f  int-like %s" % (float(s.max()), bool(np.allclose(s, np.round(s)))))

            cols = list(obs.keys())
            sec = [c for c in cols if any(h.lower() in c.lower() for h in SEC_HINTS)]
            clu = [c for c in cols if any(h in c.lower() for h in CLU_HINTS)]
            print("  section-like :", sec[:8])
            print("  cluster-like :", clu[:8])
            if lab and lab in obs:
                cc = cats(obs, lab)
                print("  label col    : %s -> %s categories" % (lab, len(cc) if cc else "not categorical"))
            elif lab:
                print("  label col    : %s NOT PRESENT" % lab)
                print("  obs cols     :", cols[:40])
            else:
                print("  obs cols     :", cols[:40])
    except Exception as e:
        print("  FAILED:", type(e).__name__, e)
