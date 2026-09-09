"""What is un-annotated, per section, for the cohorts Carlo could help with."""
import h5py, csv, collections, os, re, glob

CORPUS = "/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/corpus_sections_all.csv"
ACC_CSV = "/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/annotations/xenium_5k_broad_cell_annotations.csv"
GBM_DIR = "/lustre/scratch126/cellgen/lotfollahi/ms83/gbm/xenium"

rows = list(csv.DictReader(open(CORPUS)))
seen = set()
by = collections.defaultdict(list)
for r in rows:
    k = (r["tissue"], r["sample_name"])
    if k in seen: continue
    seen.add(k)
    by[r["tissue"]].append(r)

# which adrenocortical samples the Rahbari group annotated
acc_annot = set()
for r in csv.DictReader(open(ACC_CSV)):
    s = r.get("sample_name")
    if s:                      # the csv carries one row with a null sample_name
        acc_annot.add(s.split("__")[0])

# which glioblastoma sections gd11 annotated
gbm_annot = {os.path.basename(f)[:-5] for f in glob.glob(f"{GBM_DIR}/*.h5ad")
             if "_with_visium_niches" not in f}

for tis in ("pediatric_ovary", "adrenocortical_carcinoma", "glioblastoma",
            "hest_IDC", "hest_PAAD", "hest_LUAD", "hest_SKCM"):
    secs = by.get(tis, [])
    if not secs: continue
    tot = n_ann = c_ann = c_un = 0
    panels = collections.Counter()
    ann_list, un_list = [], []
    for r in secs:
        p = r["spatial_h5"]
        if not os.path.exists(p):
            continue
        with h5py.File(p, "r") as f:
            n = f["obs"]["cell_id"].shape[0]
            panels[len(f["var"]["gene_name"])] += 1
        tot += n
        s = r["sample_name"]
        has = (s.split("_")[0] in acc_annot) if tis == "adrenocortical_carcinoma" else \
              (s in gbm_annot) if tis == "glioblastoma" else False
        if has:
            n_ann += 1; c_ann += n; ann_list.append(s)
        else:
            c_un += n; un_list.append(s)
    print(f"== {tis}")
    print(f"   sections {len(secs)}  cells {tot:,}  panels {dict(panels)}")
    print(f"   ANNOTATED   {n_ann:>3} sections, {c_ann:>10,} cells")
    print(f"   UNANNOTATED {len(secs)-n_ann:>3} sections, {c_un:>10,} cells")
    if ann_list: print(f"     annotated: {', '.join(ann_list[:6])}{' ...' if len(ann_list)>6 else ''}")
    print()
