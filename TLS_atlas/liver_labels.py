"""Count L1/L2/L3 labels in Zichen's corrected liver object. obs only, never the matrix."""
import h5py, numpy as np, collections
from anndata.experimental import read_elem

P = "/lustre/scratch126/cellgen/lotfollahi/zh4/Liver_analysis/Data/Raw_data_split_QC_scVIfinal_broadscores_overcluster_fixed_L1L2labels_L3final.h5ad"

LY = {"b": ("b cell", "b-cell", "plasma", "plasmablast", "germinal", "follicular b"),
      "t": ("t cell", "t-cell", "cd4", "cd8", "treg", "th1", "th2", "th17", "trm", "tfh"),
      "nk": ("nk cell", "ilc", "innate lymphoid")}

with h5py.File(P, "r") as f:
    obs = read_elem(f["obs"])
print("cells:", f"{len(obs):,}")
print("patients:", obs["patient_id"].nunique() if "patient_id" in obs else "-")
print("sections:", obs["section"].nunique() if "section" in obs else "-")
print("disease:", dict(obs["disease"].value_counts()) if "disease" in obs else "-")
print()

for col in ("L1_annot", "L2_annot", "L3_annot", "leiden_scVI", "leiden_sub"):
    if col not in obs: continue
    vc = obs[col].value_counts(dropna=False)
    print(f"=== {col}: {len(vc)} distinct, {int(obs[col].isna().sum()):,} NaN")
    if len(vc) <= 12:
        for k, v in vc.items(): print(f"     {str(k):42s} {v:>10,}")
    else:
        for k, v in vc.head(60).items(): print(f"     {str(k):42s} {v:>10,}")
    print()

# lymphoid roll-up on the finest populated column
best = None
for col in ("L3_annot", "L2_annot", "L1_annot"):
    if col in obs and obs[col].nunique() > 3:
        best = col; break
if best:
    print(f"### lymphoid roll-up on {best}")
    vc = obs[best].value_counts(dropna=False)
    tot = int(len(obs))
    hit = collections.Counter(); matched = set()
    for k, v in vc.items():
        s = str(k).lower()
        for grp, keys in LY.items():
            if any(w in s for w in keys):
                hit[grp] += int(v); matched.add(str(k)); break
    for grp in ("b", "t", "nk"):
        print(f"  {grp:4s} {hit[grp]:>10,}  {100*hit[grp]/tot:5.2f}%")
    lym = sum(hit.values())
    print(f"  ALL  {lym:>10,}  {100*lym/tot:5.2f}%   (lower bound)")
    print("  matched labels:", sorted(matched))
    print("  UNMATCHED labels:", sorted(str(k) for k in vc.index if str(k) not in matched))
