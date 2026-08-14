Project planning for the cross-organ lymphoid-aggregation paper lives in `docs/`:
[PROJECT_PLAN.md](docs/PROJECT_PLAN.md) (work packages), [DECISIONS.md](docs/DECISIONS.md),
[DATA_INVENTORY.tsv](docs/DATA_INVENTORY.tsv), [DATA_REQUESTS.md](docs/DATA_REQUESTS.md),
[LOG.md](docs/LOG.md). The stages below are the existing tile-level pipeline the paper
builds on.

## Environments

Two venvs, both Python 3.11.6, living on shared NFS:

- `/nfs/team361/zh4/Environments/sigmma2` (~21 GB) — detection, assembly, corpus and bank extraction.
  scanpy 1.11.5, anndata 0.12.16, harmonypy 2.0.0, numpy 1.26.4, scikit-learn 1.9.0, zarr 3.1.0,
  h5py 3.16.0, plus the full SIGMMA model stack (torch 2.3.1, RAPIDS/cudf-cu12 25.4, cupy-cuda12x 13.6).
  The `sigmma` 2.0.0 package is an editable install pointing at the repo checkout
  `SIGMMA/SIGMMA2.0`; bank extraction additionally needs `PYTHONPATH=/nfs/team361/dj16/projects/SIGMMA`
  (it wraps dj16's `cross_tissue_extract_patches`).
- `/nfs/team361/zh4/Environments/tls_yolo` (~8 GB) — subtyping only. ultralytics 8.4.90, torch 2.6.0+cu124.

## Dependency chain

```
TLS_umap_analysis_all_tissues.ipynb
  reads  anndata/*_pooled.h5ad          <- assemble_tls_anndata.py
    reads  subtypes/{section}.parquet   <- subtype_tls_section.py   (YOLO E/P/S on H&E crops)
      reads  detections/{section}.parquet <- detect_tls_section.py  (ST-only lymphoid signature)
    reads  bank/{tissue}.h5             <- extract_ctcl_acc_bank.py (CTCL + ACC) + dj16 symlinks
    reads  corpus_sections.csv          <- build_corpus_sections.py
  all stages import tls_common.py
```

## Stages

Per-section arrays are indexed 1-based by `LSB_JOBINDEX` into `corpus_sections.csv`.

1. `build_corpus_sections.py` — enumerate the SIGMMA embedding-bank sections and resolve
   each one's H&E zarr / spatial h5 / disease / patient id from the manifest → `corpus_sections.csv`.
   Run directly (light CPU job); no array jobscript.
2. `extract_ctcl_acc_bank.py` (config `ctcl_acc_retrieval_sigmma.yaml`) — build the two
   embedding banks dj16's bank omits, CTCL and adrenocortical_carcinoma, in the same embedding
   space as the rest of the bank. Jobscripts: `extract_ctcl_acc_bank_smoke.sh` (1-slide smoke test)
   then `extract_ctcl_acc_bank.sh`.
3. `detect_tls_section.py` — detect TLS per section from the ST lymphoid signature
   (`score_genes` → grid → smooth → KMeans → top cluster → connected components) →
   `detections/{section}.parquet`. Jobscript: `detect_tls_array.sh` (`sigmma2` env).
4. `subtype_tls_section.py` — crop each TLS bbox from the H&E zarr and run the shipped two-step
   YOLO classifier (E-TLS / P-TLS / S-TLS) → `subtypes/{section}.parquet`. Jobscript:
   `subtype_tls_array.sh` (`tls_yolo` env).
5. `assemble_tls_anndata.py` — snap each subtyped/detected TLS to the 256 px tile grid, fetch its
   tiles' ST-macro embeddings from the bank, and build per-section tile-level and TLS-pooled
   AnnData → `anndata/{section}_tiles.h5ad`, `anndata/{section}_pooled.h5ad`. Jobscript:
   `assemble_tls_array.sh` (`sigmma2` env).

`.tiger.sh` variants of stages 3–5 are the same jobs with the `-U lotfollahi-training-normal`
reservation for the tiger cluster; the plain `.sh` variants run on cub (no reservation).


## Provenance notes

- The pooled set spans 14 tissues (CTCL, adrenocortical_carcinoma, glioblastoma, hest_IDC/LUAD/PAAD/SKCM,
  liver, lung, pancreas, pediatric_ovary, renal_cell_carcinoma, skin, whole_embryo).
- Detection is ST-only: HookNet's H&E TLS head does not transfer to Sanger post-stain H&E (validated
  2026-07), so the WSI-prep, stain-normalisation, GC-overlay and parameter-sweep scripts from `SIGMMA/TLS/`
  are deliberately excluded — none of them wrote the detections/subtypes/pooled files this notebook reads.
- The bank is CTCL.h5 + adrenocortical_carcinoma.h5 built by `extract_ctcl_acc_bank.py` plus symlinks to
  dj16's 12 tissue banks (external, not code here).
