# What data we actually have — measured, 2026-08-14

Measured facts about the objects in hand, from `inspect_annotations.py`. Ownership, paths
and request status live in [DATA_INVENTORY.tsv](DATA_INVENTORY.tsv); this file is what is
*inside* them. Update when a new object arrives; never guess a number here.

**Headline: every Xenium object is the 5K panel.** Skin and ccRCC both carry ~5,000 genes,
so a joint cross-organ clustering of B/T states is viable — D7 was the biggest stated risk
and it looks resolved. (Confirm the actual gene overlap, not just the count.)

---

## 1. Skin — Lloyd Steele, manually curated `[Xenium]`

`/lustre/scratch126/cellgen/lotfollahi/mm58/gplearner_reproducibility/05_gpfinder/skin/data/adata_xenium.h5ad`

**910,640 cells x 5,000 genes**

- **77 candidate label columns.** `final_annotation` … `final_annotation10`,
  `lvl5_annotation_new` … `_new13`, `combined_annotation` … `_9`. Carlo used
  `lvl5_annotation` (90 levels); `lvl5_annotation_new13` (92) also exists.
  **Which is final is unknown and cannot be guessed — one question for Lloyd.**
- `lvl0` (7): KC · VE/Pericyte · Fibroblast · Other · Myeloid · KC_Appendage · T.
  **There is no B category at the top level.**
- **B compartment is essentially absent:** `Bcell` **80 cells**, `Plasma cell` 851 — 0.1% of
  the object. Skin cannot contribute to B cell states, and becomes a negative control for
  the WP4 caller alongside whole_embryo. This is Carlo's biological point, measured.
- **The 80 is column-dependent — quote it with the column** (checked 2026-08-27 across all
  147 obs columns in `results/inspect_skin.md`):

  | columns | B count |
  |---|---|
  | 14 cols — `lvl5_annotation` + family, `Annotation`, `lvl2/3/4_annotation` | **80** |
  | `lvl1_annotation` (61 levels) | 74 |
  | 10 cols — `broad_celltypes_new`, `veryfine_celltypes*`, `mod_`, `fine_` | **no B category**; merged `Plasma cell/Bcell` = **568** |

  The two families do not reconcile: lvl5 gives B 80 + Plasma 851 = **931** (0.102%), the
  merged column gives **568** (0.062%) — a 363-cell gap, 64% of the smaller. So the columns
  disagree about the size of the whole B/plasma compartment, not just its labelling. Which
  column is final is still open with Lloyd Steele (asked 2026-08-25).

  **The conclusion is robust to that ambiguity, which is why it was safe to build on:** the
  most generous column still gives 568 in 910,640 = **0.06%**. Skin is a negative control
  under every available column. Say "80 under `lvl5_annotation`; at most 568 under any
  column; ~0.1% either way" rather than a bare "80".
- T compartment is rich: T 35,067 · Th 9,606 · Treg 9,440 · TRM_IL13+ 2,773 · T_Prolif 1,485 ·
  Tc 1,018 · Tnaive2 754 · TRM_IL17+ 512 · Treg_LRRC32+ 433 · Tnaive1 245 · T_γδ 129 ·
  ILC1/2/3 · NK 42.
- **QC:** `transcript_counts` min **10** — filtered at 10.
- **Patients:** `Sanger patient ID` 19 · `GSTT patient ID` 16. **D5 is solvable here.**
- **Disease:** `Patient_status` = AD / Psoriasis. `sample` (46) reads
  `BK18_Lesional Baseline`, `BK18_Non-lesional Baseline`, `BK18_Week 12` —
  **lesional vs non-lesional within patient, plus a treatment timepoint.** This is a real
  disease axis and largely answers D10 for skin.
- **Sections:** `sample_id` 63, format
  `output-XETG00155__0043604__BK24-SKI-27-FO-1-S3__20241010__133127`. Must be matched to the
  SIGMMA bank's section IDs before anything joins.

## 2. Skin — label transfer, not curated `[Xenium]`

`/nfs/team361/cl35/SkinH5AD/xenium_all.h5ad` — **4,720,941 cells x 5,000 genes**, 89 label columns.

Five times larger than Lloyd's curated set — a superset. `Patient_status` has 18 levels
(adds `3d_Lesional_baseline`, `3d_Week12`); `batch` has 7 (adds `3d_niche`, `healthy`).

**Never merge silently with the curated object.** Flag `annotation_source=transferred` and
keep the split visible in every figure.

## 3. ccRCC — Danyial / dj17 `[Xenium]`

`/nfs/team361/cl35/Mintflow/adata_st.h5ad` — 82 GB, **3,092,679 cells x 5,001 genes**

- `level_1_cell_type` (5) · `level_2_cell_type` (10) · `level_3_cell_type` (24).
- level_3 lymphoid: CD8+ T 207,620 · CD4+ T 128,104 · DN T 77,282 · Plasma cell 27,419 ·
  **B lymphocyte 24,542** (one label — no naive/memory/GC split).
- **35% of cells are unannotated** — 1,076,404 NaN across level_1/2/3.
- `Annotation_GEX` / `Annotation_XMic` / `Annotation_XInt` / `Annotation_Merged` are Carlo's
  spatially-derived T and macrophage states (MintFlow Xint/Xmic embeddings).
- **QC:** `transcript_counts` min **4** — filtered at 4, i.e. more permissive than skin's 10.
  **Confirms D9: thresholds differ between tissues.**
- Has a `segmentation_method` column — values still to be read (query pending).
- **No patient column.** `donor` and `batch` are both *file paths* (50 unique); `section` is
  21 more file paths. **D5's patient grouping is impossible here as-is** — ask Danyial/dj17.
  Patient IDs do exist in the scRNA object, so they are recoverable.

## 4. ccRCC T cells — Carlo `[Xenium]`

`/nfs/team361/cl35/Tcells/adata_lymphocyte.h5ad` — **351,533 cells x 5,001 genes**

`Annotation_Tcells_merged` is only 7 levels and spatially derived. **Use `lvl3_lymphoid`
(14 levels) instead** — it is the best existing candidate for our level3 T vocabulary:

| State | cells |
|---|---|
| CD4+ Tcm/Naive T cells | 134,578 |
| CD8+ Tem/Trm cytotoxic | 119,401 |
| CD4+ Treg | 40,693 |
| CD8+ Tem/Temra cytotoxic | 12,272 |
| CD4+ T helper | 10,177 |
| gamma-delta T cells | 7,735 |
| CD8+ T cells | 7,057 |
| CD8+ Tcm/Naive cytotoxic | 5,691 |
| CD4+ memory T cytotoxic | 4,536 |
| CD8+ Trm cytotoxic | 3,262 |
| MAIT | 2,926 |
| **CD4+ Follicular helper T cells** | **1,495** |
| CD4+ Tem/Effector | 1,325 |
| ILC | 385 |

**Tfh is present.** It is *the* TLS-associated T cell, so this is the single most relevant
population in the corpus so far.

`uns` already holds `rank_genes_groups__Annotation_Tcells_merged__*` — marker genes computed,
no need to redo.

## 5. ccRCC TAMs — Carlo `[Xenium]`

`/nfs/team361/cl35/Macs/adata_macrophages.h5ad` — **373,799 cells x 5,001 genes**,
`Annotation_TAMs_merged`. Not core to B/T states, but TAMs are plausible aggregate
*neighbours* in WP6.

---

## Reference objects (scRNA — no positions, but the full transcriptome)

### 6. Skin reference — Lloyd

`/lustre/.../05_gpfinder/skin/data/adata_scrna.h5ad` — **1,731,135 cells x 32,523 genes**

`lvl5_annotation` 104 levels. Filtered at >=50 genes and >=100 counts. `sample_id` 338.
`Patient_status` **15 levels**: AD, Bullous pemphigoid, DLE, Dupuytren, Healthy, …

### 7. ccRCC reference — annotated by immunologists

`/nfs/team361/cl35/Macs/RCC_upload_final_raw_counts.h5ad` — **270,855 cells x 19,736 genes**

`annotation` **107 levels**, and it carries the B compartment the spatial objects lack:

- **B:** Naïve_B.1 2,851 · Non-switched-memory_B 1,396 · Activated_B-AREG 1,129 ·
  Activated_B-RHOB 888 · Plasma-IgG 786 · Switched-memory_B 669
- **T:** CD8+T_EM / EFF.1 / EFF.2 / EMRA / preEX-CXCR4 / preEX-PMCH / EX-CCL4L2 / EX-IL10 /
  RM-CXCL13 / Act-XCL1-2 / Cycling-G1-S / Cycling-G2-M / Naive-CM · CD4+T_Naive-CM / EM /
  Act-CXCR4 / Act-NR4A1 / Act-CCL5 · CD4+Treg · MAIT · gdT_Vd1 / gdT_Vd2
- `patient` **12 unique** (PD43824, PD43948, …)

**This is where the B state vocabulary comes from.** Define B states here on 19,736 genes,
then map onto the 5K spatial panel — you cannot discover them from the panel alone.

---

## What this means per work package

- **WP1 (harmonise):** blocked on one question to Lloyd (which of 77 columns is final) and one
  to Danyial/dj17 (patient IDs). Everything else can proceed.
- **WP2 (states):** the vocabularies largely exist. T from `lvl3_lymphoid` (14 levels,
  includes Tfh); B from the ccRCC scRNA reference (6 B states + plasma). Skin contributes T
  only.
- **WP3 (co-occurrence):** solvable for skin (19 patients), **not yet for ccRCC** (no patient
  column).
- **WP4 (aggregate calling):** skin is a strong negative control — 80 B cells means no
  follicles, so any TLS-grade call there is a caller bug.
- **D7:** likely fine — both 5K panels. Verify actual gene overlap.
- **D9:** confirmed real — skin filtered at 10 transcripts, ccRCC at 4.
- **D10:** solved for skin (AD/Pso, lesional/non-lesional, timepoints). Still open elsewhere.

## Open questions, by who can answer them

| Who | Question |
|---|---|
| **Lloyd Steele** | Which of the 77 label columns is the final annotation? |
| **Danyial / dj17** | Where are the ccRCC patient IDs? `donor` is a file path. |
| **Danyial / dj17** | Why are 35% of ccRCC cells unannotated — excluded, or just not reached? |
| **us** | Do the skin/ccRCC section IDs join to the SIGMMA bank's section IDs? |
| **us** | What does `segmentation_method` contain in the ccRCC object? (query submitted) |
| **us** | Actual gene overlap between the skin and ccRCC 5K panels. |
