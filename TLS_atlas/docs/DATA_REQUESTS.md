# Data requests — drafts and tracking

**Not sent.** These are drafts for Shadi to send. Update
[DATA_INVENTORY.tsv](DATA_INVENTORY.tsv) (`requested_on`, `replied_on`) when each goes out
and comes back. Chase after 5 working days.

## Ask in two stages — look at the data in between

Most questions answer themselves once you have the file, and a question you could have
answered by opening the object costs goodwill. So keep the first message to the three
things that are **not** recoverable by looking:

1. **The path** to the annotated object (a path, not a copy, so you stay on their current version).
2. **How they annotated** — manual marker-based, reference transfer, something else. This one
   question usually returns the method, the granularity *and* the column name.
3. **What QC** — which segmentation, and any minimum transcripts per cell.

Then inspect it yourself, and follow up only on what the inspection actually raised.

Sections covered, section IDs, label depth and the count distribution are all readable from
the object — don't ask for them.

### What inspection answers, and what it can't

| | Answer by looking | Must ask |
|---|---|---|
| Which columns exist | `adata.obs.columns` | which one is **final** vs an abandoned earlier pass |
| Label depth (B/T subsets) | `value_counts()` on the label column | — |
| Sections covered, IDs used | `adata.obs['section'].unique()` | the crosswalk, only if their IDs don't match the bank's |
| Count filtering | the total-counts histogram — a hard floor at 10 means they filtered at 10 | the *reason*, and whether anything else was dropped |
| Annotation method | no | **always ask** |
| **Segmentation method** | rarely — only if recorded in `.uns` | **always ask** |

Segmentation is the one to insist on. It changes cell number, cell size and counts per cell
systematically, it is usually not recorded in the file, and its errors concentrate in
lymphoid aggregates — the densest, hardest-to-segment regions in any section.

### Credit and embargo — deliberately not in the first message

Left out on purpose: it lands better as a conversation than as a cold ask, and it is not
blocking. But it **must be settled before their data appears in a figure**, not at
submission. Tracked as a WP0 checkpoint in [PROJECT_PLAN.md](PROJECT_PLAN.md), not as a
question here.

---

## Stage 2 — after you've looked

Only send what inspection actually raised. Typical example:

> Hi <NAME>, thanks — that was really useful. One thing from looking at it: I can see
> `cell_type_v2` and `annot_fine` in `obs` — is `annot_fine` the final annotation, or is one
> of them superseded?

---

## First-look snippet

Run this on each object as it arrives; paste the output into the tissue's row notes.

```bash
python -c "import anndata as ad, sys; a=ad.read_h5ad(sys.argv[1]); print(a); print(a.obs.columns.tolist()); print(a.obs.select_dtypes('object','category').nunique()); print(a.obs.filter(regex='count|total').describe())" PATH.h5ad
```

---

## Slack versions — ready to paste

Same three asks, Slack-length, one per person. Send **dj16's first**: the others can sit
unanswered for a week at no cost, but D2 blocks the analysis that could otherwise start today.

### dj16 — unblocks D2 and D8

> Hi! I'm building on your SIGMMA embedding bank for a cross-organ lymphoid aggregate
> analysis and want to be sure I'm using the right representation. The bank stores
> `image_emb_{scale}` and `st_emb_{scale}` separately, and the TLS pipeline currently uses
> `st_emb_macro` only. For "the joint embedding" — the one where image and ST are actually
> combined — which should I use? Is it stored in the bank, or does it need recomputing from
> the checkpoint?
>
> Also, are the four `hest_*` banks spot-based (Visium/legacy ST) or imaging-based? It
> changes whether I can do cell-level annotation on them. And I noticed
> `build_corpus_sections.py` resolves paths against `sanger_MANIFEST.csv` only — do the hest
> sections have their own manifest?

### Yinshui — GBM + CTCL

> Hi Yinshui! I'm starting the cross-organ lymphoid aggregate / TLS analysis on the SIGMMA
> embedding — annotating B and T cell states across organs and disease contexts, then
> looking at what sits next to aggregates in the joint embedding. Could I use your GBM and
> CTCL annotations?
>
> • what's the **path** to the annotated objects? (a path rather than a copy, so I stay on
> your current version)
> • **how did you annotate** it — manual marker-based, reference transfer, something else?
> • what **QC** did you use — which segmentation, and any minimum transcripts per cell?
>
> Asking about QC because B and T cells sit at the low end of the count distribution, so
> the threshold changes how many lymphocytes survive, and I need the tissues comparable to
> each other.
>
> Also if you know: who owns the `pediatric_ovary` and `whole_embryo` banks, and has anyone
> started on lung or adrenocortical carcinoma?

### Carlo — skin

Carlo proposed the project, so no "Yinshui pointed me to you" framing — they already know
why you're asking.

> Hi Carlo! I'm getting started on the cross-organ TLS / lymphoid aggregate analysis —
> could I use your skin annotations?
>
> • what's the **path** to the annotated object?
> • **how did you annotate** it?
> • what **QC** did you do — which segmentation, and any minimum transcripts per cell?
>
> Asking about QC because B and T cells sit at the low end of the count distribution, so the
> threshold changes how many lymphocytes survive and I need the tissues comparable to each
> other.

Follow up separately, not in this message: as the person who proposed the project, Carlo is
the right one to settle **D1** (include the non-malignant tissues, or stay cancer-only?) and
**D4** (where they would draw the line between a lymphoid aggregate and a TLS). Both change
what gets built, and both are cheaper as a 15-minute conversation than a Slack thread.

### Jonas — liver

> Hi Jonas! I'm working on a cross-organ analysis of lymphoid aggregates and TLS using the
> SIGMMA joint embedding — annotating B and T cell states across organs and disease
> contexts. Yinshui pointed me to you for the liver annotations. Would you be happy to
> share them?
>
> • what's the **path** to the annotated object? (a path rather than a copy, so I stay on
> your current version)
> • **how did you annotate** it — manual marker-based, reference transfer, something else?
> • what **QC** did you use — which segmentation, and any minimum transcripts per cell?
>
> Asking about QC because B and T cells sit at the low end of the count distribution, so
> the threshold changes how many lymphocytes survive, and I need the tissues comparable to
> each other. I'll dig into the object myself for everything else.

### Marta — pancreas

> Hi Marta! I'm working on a cross-organ analysis of lymphoid aggregates and TLS using the
> SIGMMA joint embedding — annotating B and T cell states across organs and disease
> contexts. Yinshui pointed me to you for the pancreas annotations. Would you be happy to
> share them?
>
> • what's the **path** to the annotated object? (a path rather than a copy, so I stay on
> your current version)
> • **how did you annotate** it — manual marker-based, reference transfer, something else?
> • what **QC** did you use — which segmentation, and any minimum transcripts per cell?
>
> Asking about QC because B and T cells sit at the low end of the count distribution, so
> the threshold changes how many lymphocytes survive, and I need the tissues comparable to
> each other. I'll dig into the object myself for everything else.

### Adam — renal cell carcinoma

> Hi Adam! I'm working on a cross-organ analysis of lymphoid aggregates and TLS using the
> SIGMMA joint embedding — annotating B and T cell states across organs and disease
> contexts. Yinshui pointed me to you for the renal cell carcinoma annotations. Would you be happy to
> share them?
>
> • what's the **path** to the annotated object? (a path rather than a copy, so I stay on
> your current version)
> • **how did you annotate** it — manual marker-based, reference transfer, something else?
> • what **QC** did you use — which segmentation, and any minimum transcripts per cell?
>
> Asking about QC because B and T cells sit at the low end of the count distribution, so
> the threshold changes how many lymphocytes survive, and I need the tissues comparable to
> each other. I'll dig into the object myself for everything else.

---

## Per-person notes

**Yinshui — glioblastoma (+ CTCL already done).** Ask for both in one message. Also the
best person to ask *who owns* `pediatric_ovary` and `whole_embryo`, and whether anyone has
started on lung or adrenocortical_carcinoma — worth checking before annotating them from
scratch.

**Carlo — skin.** *Proposed the project* — so also the right person for the scope decisions
D1 and D4, in a conversation rather than a message. Separately, confirm the cohort matches
the bank's skin/beacon sections; the atlas notes treat skin as non-malignant, so check
whether their annotation covers a disease context or healthy skin.

**Jonas — liver.** Non-malignant with clinical sub-labels (AIH/PBC/PSC/RAIH/RPSC) already
in `james_xenium_metadata_20251115.csv`. Ask whether their cell labels are per-disease or
pooled, since liver is the strongest non-cancer contrast in the corpus.

**Marta — pancreas.** Clarify whether this is the non-malignant pancreas bank or overlaps
`hest_PAAD` — if they overlap, we need to avoid double-counting the same tissue.

**Adam — renal cell carcinoma.** Standard ask.

---

## In-house annotation queue

No owner found, so these are ours (see WP0/WP1 in the plan):

- **lung** — also has no preservation metadata in the corpus (`sample_type = unknown`);
  chase that separately.
- **adrenocortical_carcinoma** — bank was built locally, so no upstream annotator exists.
- **hest_IDC / LUAD / PAAD / SKCM** — public HEST sections; annotate in-house or transfer.

Decide per tissue: curate, or transfer labels from annotated organs. Whichever it is,
record it as `annotation_source` (`curated` / `transferred`) and keep the two apart in
every figure.

---

## Coverage requests — raised 2026-09-04 by the section-join audit

**Not sent.** Both come from `results/section_join_audit.md`
(`section_join_audit.py`). Both are "do these runs exist and can we have them" — cheap
questions, and neither is answerable by looking.

Two things *not* to ask, because inspection settled them:

- **Whether `-sNN` variants are the same section.** They are not. `CV1-KID-0-FT-1` holds
  62,947 cells and `CV1-KID-0-FT-1-s5` holds 87,470, with different coordinates; each has its
  own directory and `spatial_data_processed.h5`. And Ciro's CTCL object contains *both*
  `DG33-...-s3` and `-s4`, so the annotation itself distinguishes them. The suffix is a real
  serial-section number. See the D35 addendum.
- **Which sections each annotation covers.** Read off `sample_id` / `batch_renamed`.

### cs59 (Ciro Ramirez Suastegui) — CTCL coverage

58 of the 78 sections in `bank/CTCL.h5` join. Both sides hold 78, made of different sections.

> Hi Ciro — thanks again for the MF object, the join worked and I have 58 of the 78 sections in `bank/CTCL.h5`
> covered. Two gaps I'd like to close. First, your `sample_id` includes 20 sections we don't
> hold at all — DG14, DG16, DG18, DG19, DG21, DG35, and DG37 through DG45. Are those Xenium
> runs available to us? That would take the annotated set from 58 to 78. Second, 20 sections
> we do hold aren't in your annotation, all the AX donors plus P677A — were those excluded
> deliberately (QC, or not MF), or just not annotated yet?
>
> Also still open from before: what the cohort actually is — stage, treatment — since I can't
> describe the dataset in a methods section without it.

### Danyial (+ Carlo) — ccRCC coverage: the DI donors

33 of the 54 sections in `bank/renal_cell_carcinoma.h5` join. 21 of them have no
`batch_renamed` entry, and 17 `batch_renamed` values match nothing in the bank.

> Hi — I've joined the ccRCC annotation against the SIGMMA bank and 33 of our 54 sections
> match. Eleven of the sections in your object are DI donors — DI10, DI12 and DI13 — and no
> DI donor exists anywhere in our corpus, which only has CV1 to CV9. Are DI part of the same
> cohort, and can we ingest those Xenium runs? That would take us from 33 to 44 annotated
> sections. Separately, the 21 bank sections with no counterpart are mostly extra serial
> sections from blocks you did annotate (e.g. we hold CV1-KID-0-FT-1-s5 alongside
> CV1-KID-0-FT-1) — no action needed, I just want to confirm those were one-section-per-block
> by design.

### Tracking

| Who | What | Sent | Chase after |
|---|---|---|---|
| cs59 | 20 DG* runs; why AX excluded; cohort description | — | — |
| Danyial / Carlo | DI donor runs; confirm one-section-per-block | — | — |

---

## Section-name chase table — 2026-09-04

**Neither side of these mismatches is a name this project chose.** One side is dj16's
embedding-bank section ids, the other is the annotator's. So for lung the person who knows
what `sample_id` means (dp26) and the person who knows what `_O-S6` means (dj16) are different
people, and the crosswalk may exist with neither.

Checked first, so don't re-check: `sanger_MANIFEST.csv` has columns `sample_name`,
`hematoxylin_eosin_image`, `index`, `spatial_preprocessed`, `annotation`. Its 16 lung rows use
the bank's long form, and the `annotation` column is **NaN for every one**. There is no crosswalk
in the manifest.

### Where each name comes from

| role | file | field | owner |
|---|---|---|---|
| section index | `ss69/TLS/corpus_sections_all.csv` | `sample_name` | built here, names copied from the bank ↓ |
| **embedding bank** | `/nfs/team361/dj16/projects/SIGMMA/outputs/cross_tissue_retrieval/sigmma_dense_attnpool_gex_svg_a01/36852/embeddings_step2000_allsplit/{lung,skin}.h5` (symlinked as `zh4/SIGMMA/TLS/bank/*.h5`) | `section_id` dataset | **dj16** |
| embedding bank, CTCL | `/lustre/scratch126/cellgen/lotfollahi/zh4/SIGMMA/TLS/bank/CTCL.h5` (a real file, built here) | `section_id` | us, via `extract_ctcl_acc_bank.py` |
| path crosswalk | `/lustre/scratch126/cellgen/lotfollahi/dj16/data/sanger_in_house_xenium/sanger_MANIFEST.csv` | `sample_name` | **dj16** |
| **lung annotation** | `/nfs/pam_01/team348/dp26/Xenium_Lung_PA/cellassign_result/cellassign_full_result_xenium_merged_Oct_parsed_filtered_29Nov25.csv` | `sample_id` (28 values) | **dp26** (Duy Pham), via Amir |
| **skin annotation** | `/lustre/scratch126/cellgen/lotfollahi/mm58/gplearner_reproducibility/05_gpfinder/skin/data/adata_xenium.h5ad` | obs `xenium_id` (63 values) | annotated by **Lloyd Steele**, but this copy lives in **mm58**'s project — may be stale |
| **CTCL annotation** | `/lustre/scratch126/cellgen/lotfollahi/ss69/mf_xe_v2_20260825_3d675be33d.h5ad` | obs `sample_id` (78 values) | **cs59** (Ciro) |
| **ccRCC annotation** | `/nfs/team361/cl35/Mintflow/adata_st.h5ad` | obs `batch_renamed` (50 values) | **Danyial**, via **cl35** (Carlo) |

### LUNG — 4 of 16 sections joined. Ask dp26.

Their `sample_id` drops both the block letter and the section number:

| `bank/lung.h5` `section_id` | nearest value in dp26's CSV `sample_id` |
|---|---|
| `TB16-0266_RML_O-S6` | `TB16-0266_RML` |
| `TB16-1337_LLL_C-S5` | `TB16-1337_LLL` |
| `TB16-1337_RML_G-S5` | `TB16-1337_RML` |
| `TB17-0628_RMI_C-S7` | `TB17-0628_RMI` |
| `TB17_0361_LLL_P-s5` | `TB17_0361_LLL` |
| `TB17_0361_RLL_C-S5` | `TB17_0361_RLL` |
| `TB18_0499_RLL_E1-S4` | `TB18_0499_RLL` |
| `TB18_0499_RML_D1-S4` | `TB18_0499_RML` |
| `TB21_0089_LUL_A1-S4` | `TB21_0089_LUL` |
| `TB21_0089_RML_D1-S4` | `TB21_0089_RML` |

Not automatable: their 28 values are internally inconsistent — some carry a block letter
(`TB17_0361_LUL_N`, `TB16_0266_LLL_K`), some do not (`TB16-1337_LLL`).

> **Ask dp26:** does `sample_id` identify the **lobe/block** or the **individual section**? If
> the lobe, `TB16-0266_RML` covers our `TB16-0266_RML_O-S6` and lung goes from 4 usable
> sections to 14. If the section, then 22 of your values are runs absent from the bank — can we have
> them?

### SKIN — 18 of 84 sections joined. Decodable; ask only to confirm.

Their `xenium_id` merges **pairs** of our sections, in two forms:

| `bank/skin.h5` `section_id` (two sections) | `adata_xenium.h5ad` `xenium_id` (one value) | form |
|---|---|---|
| `BK24-SKI-28-FO-1-s3` + `BK24-SKI-28-FO-2-s3` | `BK24-SKI-28-FO-1-2-S3` | two FO numbers, one section |
| `BK25-SKI-27-FO-2-s3` + `BK25-SKI-27-FO-4-s3` | `BK25-SKI-27-FO-2-4-S3` | two FO numbers, one section |
| `BK30-SKI-28-FO-1-s3` + `BK30-SKI-28-FO-1-s4` | `BK30-SKI-28-FO-1-S3-4` | one FO, two sections |
| `BK39-SKI-27-FO-2-s3` + `BK39-SKI-27-FO-2-s4` | `BK39-SKI-27-FO-2-S3-4` | one FO, two sections |

`--merged-ok` exists for exactly this but only splits on `_`, so it never matched these.
Decoding them is worth roughly 8 sections, with the standing caveat that the two sections
share one annotation and cannot be separated again.

The remaining ~25 unmatched are a genuine extra serial series nobody annotated:
`BK25-SKI-27-FO-5-S7-A1` through `-S51-D2`.

> **Ask Lloyd Steele (via Carlo):** in `xenium_id`, does `FO-1-2-S3` mean sections FO-1 and
> FO-2 were annotated together on one slide? And is `mm58`'s copy current, or should we take
> the object from you directly?

### Tracking

| Who | What | Worth | Sent |
|---|---|---|---|
| dp26 | does `sample_id` name the lobe or the section | lung 4 → 14 sections | — |
| Lloyd Steele / Carlo | confirm the `FO-1-2-S3` merge; is mm58's copy current | skin +8 sections | — |
| cs59 | 20 `DG*` runs; why `AX` excluded; cohort description | CTCL 58 → 78 | — |
| Danyial / Carlo | `DI10`/`DI12`/`DI13` runs | ccRCC 33 → 44 | — |
| dj16 | does the bank's `section_id` carry a shorter alias anywhere | would settle lung without dp26 | — |

## Messages — drafted 2026-09-04, not sent

Background for all of these, in one place:
[MATCH_SLICE_QUESTION.md](MATCH_SLICE_QUESTION.md).

Each names the exact file and column, states what was already measured so nobody re-checks it,
and asks only the part that is not inspectable. Send **dp26's first** — it is worth the most
and costs one line to answer.

### 1 · dp26 (Duy Pham) — lung, `sample_id`. cc Amir

> Hi Duy — I'm joining your lung cellassign annotation onto the SIGMMA embedding bank for a
> cross-organ lymphoid-aggregate analysis, and I'm stuck on one naming question.
>
> The two files disagree on section names:
> - `cellassign_full_result_xenium_merged_Oct_parsed_filtered_29Nov25.csv`, column `sample_id` — 28 values, e.g. `TB16-0266_RML`
> - dj16's `embeddings_step2000_allsplit/lung.h5`, dataset `section_id` — e.g. `TB16-0266_RML_O-S6`
>
> The `sample_id` values read like the `section_id` values with the block letter and section
> number removed. **Does `sample_id` identify the lobe/block, or one specific section?** If the
> lobe, I can attribute the labels to whichever section is in the bank for that block, taking
> the analysis from 4 usable sections to 14. If a specific section, then 22 `sample_id` values
> have no counterpart in `lung.h5` — could we get those runs?
>
> One thing that makes me unsure it's a simple rule: some of your values do carry a block
> letter (`TB17_0361_LUL_N`, `TB16_0266_LLL_K`) and others don't (`TB16-1337_LLL`), so I'd
> rather not guess. I already checked `sanger_MANIFEST.csv` for a crosswalk — its lung rows use
> the long form and its `annotation` column is empty, so it doesn't answer this.

### 2 · Lloyd Steele — skin, `xenium_id`. via Carlo

> Hi Lloyd — I'm using your skin Xenium annotation for a lymphoid-aggregate analysis and have
> two quick questions.
>
> The file I'm reading is
> `/lustre/scratch126/cellgen/lotfollahi/mm58/gplearner_reproducibility/05_gpfinder/skin/data/adata_xenium.h5ad`,
> using obs `lvl5_annotation_new13` and `xenium_id` (63 values). **Is that copy current, or
> should I take the object from you directly?** It sits inside someone else's project so I
> can't tell how old it is.
>
> Second, `xenium_id` seems to merge pairs of the section names in dj16's
> `embeddings_step2000_allsplit/skin.h5`. `adata_xenium.h5ad` has `BK24-SKI-28-FO-1-2-S3` where
> `skin.h5` has `BK24-SKI-28-FO-1-s3` and `BK24-SKI-28-FO-2-s3` separately, and
> `BK30-SKI-28-FO-1-S3-4` where `skin.h5` has `-FO-1-s3` and `-FO-1-s4`. **Does that mean the
> two were annotated together on one slide?** If so I'll treat them as one unit — I just want
> to be sure the labels don't land on the wrong tissue.
>
> Related and separate: the annotation gives **80 B cells in 910,640**. Ciro's MF skin object,
> using the same reference vocabulary, gives 116,241. I'd expect inflamed skin to have far
> fewer B cells than a lymphoma, but three orders of magnitude surprised me — is that the
> biology, or would you read it as B cells being under-called here?

### 3 · cs59 (Ciro Ramirez Suastegui) — CTCL, `sample_id`

> Hi Ciro — thanks again for the MF object
> (`/lustre/scratch126/cellgen/lotfollahi/ss69/mf_xe_v2_20260825_3d675be33d.h5ad`). The join
> worked: `majority_reference` gave 58 of the 78 CTCL sections in dj16's bank and 2.5M cells, keyed on
> `(sample_id, cell_id)` since `cell_id` alone repeats across sections.
>
> Two gaps. `sample_id` includes 20 sections absent from `bank/CTCL.h5` — DG14, DG16, DG18,
> DG19, DG21, DG35, and DG37 through DG45. **Are those Xenium runs available?** That would take
> the annotated set from 58 to 78. And 20 sections that are in `CTCL.h5` have no `sample_id`
> entry — all the AX donors plus P677A. **Were those left out deliberately (QC, or not MF), or
> just not annotated yet?**
>
> Still open from before: what the cohort is — stage, treatment. I can analyse without it but
> can't describe the dataset in a methods section.
>
> Also worth flagging: `ann_l0_ref`, `ann_l1_ref`, `ann_l4_ref` and `ann_l5_ref` are all empty
> (0 categories) in the object, so `majority_reference` is the only usable label column. Was
> that intended?

### 4 · Danyial — ccRCC, `batch_renamed`. via Carlo (cl35)

> Hi — I've joined the ccRCC annotation (`/nfs/team361/cl35/Mintflow/adata_st.h5ad`, obs
> `level_3_cell_type`, keyed on `batch_renamed` + `cell_id`) onto dj16's
> `embeddings_step2000_allsplit/renal_cell_carcinoma.h5`. 33 of its 54 sections match,
> 1.6M cells.
>
> The one thing I can't resolve from the files: 11 `batch_renamed` values are **DI** donors —
> DI10, DI12, DI13 — and no DI donor appears anywhere in the bank, which holds only CV1 to CV9.
> **Are DI part of the same cohort, and can those Xenium runs be ingested?** That would take
> the analysis from 33 to 44 annotated sections.
>
> The other 21 unmatched sections are a bank-side thing, not an annotation gap:
> `renal_cell_carcinoma.h5` holds extra serial sections from blocks that were annotated —
> `CV1-KID-0-FT-1-s5` alongside `CV1-KID-0-FT-1` — and I confirmed those are genuinely
> different sections (62,947 cells against 87,470), so no action needed. I just want to check
> that one-section-per-block was the intent.

### 5 · dj16 — the bank's `section_id`

> Hi — quick one about the embedding bank. I'm reading `section_id` from
> `/nfs/team361/dj16/projects/SIGMMA/outputs/cross_tissue_retrieval/sigmma_dense_attnpool_gex_svg_a01/36852/embeddings_step2000_allsplit/{lung,skin}.h5`
> (via the symlinks in `zh4/SIGMMA/TLS/bank/`).
>
> Those ids are the long form, e.g. `TB16-0266_RML_O-S6`. dp26's lung annotation
> (`cellassign_full_result_xenium_merged_Oct_parsed_filtered_29Nov25.csv`, column `sample_id`)
> uses a shorter form, `TB16-0266_RML`. **Do you know where `section_id` originates, and
> whether a shorter alias is recorded anywhere?** I checked `sanger_MANIFEST.csv` — it uses the
> long form and its `annotation` column is empty.
>
> If the long form comes straight from the Xenium output directory names, that's answer enough
> and I'll take the question to the annotator instead.
