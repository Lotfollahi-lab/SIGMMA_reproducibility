# RUNBOOK — TLS_atlas

Operational facts only. **Overwritten, always current** — not a journal (that is `docs/LOG.md`
and `docs/DECISIONS.md`, both append-only; `notes/STATUS.md` is the where-am-I file).

No credentials in this file. Farm auth is the SSH key in the agent (`~/.ssh/agent`).

---

## Access

| Host | Use |
|------|-----|
| `farm22-head1`, `farm22-head2` | LSF head nodes — submit only, no compute |
| `cub22`, `tiger22` | GPU clusters |
| `gen22` | general |

```bash
ssh ss69@farm22-head1
```

**These hostnames only resolve on the Sanger network or VPN.** Off-VPN they fail with
`Could not resolve hostname` — that is a DNS symptom, not a key or account problem
(confirmed 2026-08-18). Connect the VPN first.

**LSF cost code depends on the cluster — using the wrong one is rejected at submit.**

| Cluster | Queue | `#BSUB -G` |
|---|---|---|
| farm22 (CPU) | `normal` | **`team361`** |
| cub22 / tiger22 (GPU) | `training-normal` | **`s10396`** |

`s10396` is the GPU cost code; farm22 rejects it (observed 2026-08-17). Every `bsub` in
this project follows the table: `q1_array.sh`, `grade_tls_array.sh` and
`gaba_proximity_array.sh` are farm22/`team361`; `detect_`, `subtype_` and
`assemble_tls_array.sh` are GPU/`s10396`, with `.tiger.sh` variants alongside.

## Environments

| Env | Activate | Used by |
|-----|----------|---------|
| `sigmma2` | `source /nfs/team361/zh4/Environments/sigmma2/bin/activate` | detection, assembly, Q1, GABA proximity |
| `tls_yolo` | (separate env — ultralytics) | `subtype_tls_section.py` only |

Scripts run from the farm-side copy, **not** this laptop repo:

```
/nfs/users/nfs_z/zh4/Important/Zichen_codebase/SIGMMA/TLS_Integrated/scripts
```

## Writing: only ever under ss69

Other people's areas are **read-only** to this project. `tls_common.in_root` points at zh4,
and hardcoded paths read from dj16, cl35, mm58, ms83, am74, dp26 and cs59. None may be
written to.

Build every destination through the guard, which raises rather than letting a write land in
someone else's directory:

```python
f = tc.out_path("plots", "pipeline", "fig.png")     # under out_root, parent created
tc.out_path("/lustre/.../zh4/SIGMMA/TLS/x.csv")     # ValueError
```

Use `tc.resolve(...)` to READ an inherited artefact; never write through it.
`build_corpus_sections.py` originally wrote to zh4 — that is what this prevents recurring.

## Paths

| What | Path |
|------|------|
| SIGMMA repo root | `/nfs/users/nfs_z/zh4/Important/Zichen_codebase/SIGMMA` |
| Atlas repo (signatures, YOLO ckpts) | `<repo_root>/TLS_atlas/Pan-Cancer_Spatial_Atlas_TLS-main` |
| Output root | `/lustre/scratch126/cellgen/lotfollahi/zh4/SIGMMA/TLS` |
| Embedding bank (per-tissue h5) | `<out_root>/bank/<tissue>.h5` |
| Corpus manifest | `<out_root>/corpus_sections.csv` |
| Detections | `<out_root>/detections/<section>.parquet` |
| Subtypes (E/P/S) | `<out_root>/subtypes/<section>.parquet` |
| H&E crops | `<out_root>/crops/<tissue>/<section>/<tls_id>.png` |
| LSF logs | `<out_root>/logs/` |
| SIGMMA checkpoint | `.../dj16/projects/sigmma_outputs/checkpoints/sigmma_dense_attnpool_gex_svg_a01/36852/checkpoint-step2000.pth` |
| UNI backbone | `/nfs/team361/dj16/projects/SIGMMA/assets/ckpts/uni_h/` |

### Donated annotation objects

| Tissue | Path | Shape |
|--------|------|-------|
| ccRCC (MintFlow) | `/nfs/team361/cl35/Mintflow/adata_st.h5ad` | 3,092,679 × 5,001 |
| Skin (Steele) | `/lustre/scratch126/cellgen/lotfollahi/mm58/gplearner_reproducibility/05_gpfinder/skin/data/adata_xenium.h5ad` | 910,640 × 5,000 |
| ACC broad (Rahbari) | `/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/annotations/xenium_5k_broad_cell_annotations.csv` | 76,161 cells x 6 samples, broad classes only |
| ACC sample sheet | same dir, `xenium_sample_metadata_27Aug.xlsx` | 28 samples; `hm14_Included_In_Study` marks the 9 kept |
| GBM (Grant, via Marta) | `/lustre/scratch126/cellgen/lotfollahi/ms83/gbm/xenium/*.h5ad` | one file per section; label col `predictions`; IGNORE `*_with_visium_niches.h5ad` |
| Liver (Zichen) | `/lustre/scratch126/cellgen/lotfollahi/zh4/Liver_analysis/Data/Raw_data_split_QC_scVIfinal_broadscores_overcluster_fixed_L1L2labels_L3final_lowqual.h5ad` | 1,809,727 x 5,101; **use `L1_annot`** (Immune 462,046 / Low quality 1,347,679 / Lymphoid 2). `L2_annot` and `L3_annot` are single-category 'Low quality', confirmed through anndata, not our reader. `leiden_L3` has 66 clusters if a mapping arrives. |
| Lung PA (Duy Pham) | `/nfs/pam_01/team348/dp26/Xenium_Lung_PA/cellassign_result/cellassign_full_result_xenium_merged_Oct_parsed_filtered_29Nov25.csv` | cellassign calls, column `cellassign_pred_max`; raw data at `/nfs/t348_imaging/Mo_Josie_collab/Xenium_PA_dataset` (no morphology_focus - read with `morphology_focus=False`); **farm22 head nodes only, not tiger22** |
| ALL TISSUES, cross-ref (am74) | `/lustre/scratch126/cellgen/lotfollahi/am74/merged_expression_from_corpus110m_commongenes/` | CellTypist over all organ atlases, 40M cells; chunked h5ad + `*_labels.csv` keyed on cell_id |
| CTCL (Ciro) | `/nfs/team298/cs59/eCTCL/.../...3d675be33d.zarr` | ZARR, not h5ad; filter on `disease`; **permission denied at /nfs/team298/cs59** |

Join route: **on `cell_id` against the corpus's own `spatial_h5`**, whose `obsm/spatial` is
already in bank pixel coordinates — no micron-to-pixel registration needed. ccRCC overlap
98.2%. Read single obs columns with `check_join.obs_col()` (h5py categorical-aware) so an
82 GB object costs a few hundred MB, not 68.

Skin joins on **`xenium_id`**, not `Sample ID` (which carries batch values and drops our slide suffix); cell types in `lvl5_annotation_new13`.

Open annotation questions live in `notes/STATUS.md` (which skin label column is final; where
ccRCC patient IDs live).

## Coordinate conventions

- `obsm/spatial` is in **H&E zarr pixels at 0.5 µm/px**. `mpp = 0.5`, so **µm = px × 0.5**.
- Tile grid: `fov = 256` px = **128 µm**. Snap with `tc.snap_tiles`.
- H&E zarr is `(C, H, W)` uint8; crop with `tc.he_crop` (returns HWC, clamped).
- Detection grid default `--grid-px 32` = 16 µm bins.
- `read_spatial` X is log1p.

## Panel facts — Xenium Human 5K Pan Tissue & Pathways

Design `hAtlas_v1.1`, **5,001 gene targets** (+ 40 negative control, 21 genomic control,
3,291 deprecated codewords). Verified 2026-08-18 against
`https://cdn.10xgenomics.com/raw/upload/v1715644508/software-support/Xenium-panels/5K_panel_files/xenium_human_5k_gene_expression.json`.
The ccRCC object's 5,001 genes match the stock panel exactly (no custom add-on); the skin
object has 5,000, so one gene was dropped somewhere — unresolved.

**Probe sets per gene = the sensitivity lever.** Low-probe genes give few transcripts per cell;
do not make per-cell negative calls on them.

GABA pathway — all present:

| Gene | Role | Probes |
|------|------|--------|
| `GAD1` / `GAD2` | GABA synthesis (producer marker) | 3 / 2 |
| `GABBR1` / `GABBR2` | GABA_B receptor (the drugged target) | 3 / 2 |
| `ABAT` | GABA degradation | 3 |
| `SLC6A1` / `SLC6A12` | GABA transport | 2 / 2 |
| `GLS` | glutamine→glutamate substrate supply | 2 |

15 GABA_A subunits also present: `GABRA1-6`, `GABRB2`, `GABRB3`, `GABRD`, `GABRG1-3`,
`GABRP`, `GABRQ`, `GABRR3`.

**NOT on the panel** — this is what `audit_corpus.py` was written to find out:

| Missing | Consequence |
|---------|-------------|
| `CCL21` | T-zone chemokine logic runs on `CCL19` + `CXCL12` + `CXCL13` only. Affects D4 |
| `JCHAIN` | plasma cells must be called on `MZB1` / `XBP1` / `SDC1` |
| `IGHM`, `IGHG1` | **no immunoglobulin genes at all** — antibody class switching and Ig production are not measurable. Closest functional proxy is `AICDA` (3 probes) |
| `PTPRC` (CD45), `LTB` | — |

E/P/S subtyper markers are all present: `CR2`, `FCER2`, `LAMP3`, `AICDA`, `BCL6`, `MS4A1`,
`CD79A`, `CD79B`, `CD19`, `MZB1`, `CXCL13`, `CCL19`.

## Running things

Array jobs (one section per index; `--idx` is 1-based into `corpus_sections.csv`):

```bash
bsub < detect_tls_array.sh      # ST-signature detection, CPU
bsub < subtype_tls_array.sh     # YOLO E/P/S, needs tls_yolo env
bsub < assemble_tls_array.sh
bsub < q1_array.sh
bsub < gaba_proximity_array.sh  # ccRCC GABA-neighbourhood covariates
```

`.tiger.sh` variants are the same jobs pointed at the tiger22 GPU cluster.

Single section. **Submit it, do not run it on a head node** — `farm22-head1/2` are
submit-only, and these read multi-GB objects:

```bash
bsub -G team361 -q normal -n 2 -M 16000 -R "select[mem>16000] rusage[mem=16000] span[hosts=1]" \
  -o logs/%J.out -e logs/%J.err \
  "cd ~/SIGMMA_reproducibility/TLS_atlas && source /nfs/team361/zh4/Environments/sigmma2/bin/activate && python detect_tls_section.py --idx 1"
```

### Three more, learned 2026-09-03

5. **`TLS_CORPUS` must be set explicitly for anything outside the 8 cancer tissues.** skin,
   lung, liver, pancreas, ovary and whole_embryo are not in zh4's 184-row
   `corpus_sections.csv`. Use
   `export TLS_CORPUS=/lustre/scratch126/cellgen/lotfollahi/$USER/TLS/corpus_sections_all.csv`
   (450 sections). Before 8bf22e8 an unset `TLS_CORPUS` silently resolved to `.` and every
   `load_corpus()` raised `IsADirectoryError`.
6. **The skin object joins on `xenium_id`, not `batch_renamed`** — 33 exact matches of 84
   sections, plus `--cell-id-col cell_id`. About 51 sections skip because some `xenium_id`
   values are two sections concatenated with `_`. Re-derive with `skin_join_check.py`.
7. **`bjobs` empty seconds after submitting means the job died, not finished.** A real
   `validate_detections.py` run holds RUN for minutes. The Python traceback is in
   `logs/*.err`; the `.out` file only carries LSF's summary and its exit code.

### Four things that cost a round trip every time

1. **`python` does not exist until the env is activated.** A bare `python` on the farm returns
   "Command 'python' not found". `source /nfs/team361/zh4/Environments/sigmma2/bin/activate`
   first — that is what provides it.
2. **Run from `TLS_atlas/`, not the repo root.** Every script does `import tls_common`, which
   resolves against the working directory. From `~/SIGMMA_reproducibility` it is
   `ModuleNotFoundError` even with the env active.
3. **`scp` runs on the Mac, not inside the farm session.** Issued on the farm it becomes
   farm→farm, the source does not exist, and it prompts for a password because the head nodes
   have no key between them. Better: commit on the Mac, `git pull` on the farm.
4. **Grep only the NEW job's log.** `logs/jupyter.*.out` matches every past session, so a
   stale token from a dead job looks current. Use `logs/jupyter.<jobid>.err`.

### Where `validate_detections.py` writes — two filesystems

| output | path |
|---|---|
| report | `~/SIGMMA_reproducibility/TLS_atlas/results/validation_<tissue>.md` (repo, relative to cwd) |
| figure | `<out_root>/plots/validation/<section>.png` (lustre) |

Pull both to the laptop from a **local** Mac terminal:

```bash
cd ~/work/projects/SIGMMA_reproducibility && mkdir -p TLS_atlas/results/plots/validation
scp ss69@farm22-head1:~/SIGMMA_reproducibility/TLS_atlas/results/validation_*.md TLS_atlas/results/
rsync -av ss69@farm22-head1:/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/plots/validation/ TLS_atlas/results/plots/validation/
```

### Notebook on a compute node

`jupyter.sh` is farm22 / `normal` / `team361`, activates `sigmma2`, and starts JupyterLab in the
**submission directory** — so submit from `TLS_atlas/` or `import tls_common` fails in every cell.

```bash
cd ~/SIGMMA_reproducibility/TLS_atlas && mkdir -p logs && bsub < jupyter.sh
bjobs -w                                            # wait for RUN, note the jobid
grep -h "=== NODE\|token=" logs/jupyter.<jobid>.*   # THAT job only, not the glob
```

Then from a **local** Mac terminal, and leave it running:

```bash
ssh -N -L 8899:<node>:<PORT> ss69@farm22-head1
```

Open `http://localhost:8899/lab` and paste the token. Do not switch kernels: the job activates
`sigmma2` before launching, so the default kernel is already correct.

```bash
bkill <jobid>     # WHEN YOU FINISH. Closing the browser does not release the reservation.
module load cellgen/job-query && job-query --id <jobid> --json    # then right-size the next ask
```

## Gotchas

- **Per-cell TLS membership is not persisted.** `detect_tls_section.py` computes `cell_comp`
  but writes only per-TLS aggregates, so downstream scripts reconstruct the footprint from the
  stored bbox (`x0,y0,x1,y1`) — the same footprint the YOLO subtyper crops. Re-run detection if
  you need exact component membership.
- Changing `--score` (`score_genes` vs `mean`) changes which regions are found — re-detect the
  whole corpus rather than mixing, and pass the same `--score` downstream (D19).
- HookNet's H&E TLS head does not transfer to Sanger post-stain H&E (validated 2026-07).
- Detection is ST-only; iSTAR super-resolution is deliberately skipped (unneeded at Xenium
  single-cell resolution).
