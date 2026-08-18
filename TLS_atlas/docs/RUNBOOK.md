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

Join route: **on `cell_id` against the corpus's own `spatial_h5`**, whose `obsm/spatial` is
already in bank pixel coordinates — no micron-to-pixel registration needed. ccRCC overlap
98.2%. Read single obs columns with `check_join.obs_col()` (h5py categorical-aware) so an
82 GB object costs a few hundred MB, not 68.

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

Single section, interactively:

```bash
python detect_tls_section.py --idx 1
python gaba_proximity_section.py --idx 1
```

Notebook on a compute node (`jupyter.sh` prints the tunnel command it needs):

```bash
ssh -N -L 8899:<compute-node>:<PORT> ss69@farm22-head1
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
