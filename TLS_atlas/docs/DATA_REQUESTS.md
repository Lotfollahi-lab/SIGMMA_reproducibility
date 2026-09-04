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

58 of our 78 sections join. Both sides hold 78, made of different sections.

> Hi Ciro — thanks again for the MF object, the join worked and I have 58 of our 78 sections
> covered. Two gaps I'd like to close. First, your `sample_id` includes 20 sections we don't
> hold at all — DG14, DG16, DG18, DG19, DG21, DG35, and DG37 through DG45. Are those Xenium
> runs available to us? That would take the annotated set from 58 to 78. Second, 20 sections
> we do hold aren't in your annotation, all the AX donors plus P677A — were those excluded
> deliberately (QC, or not MF), or just not annotated yet?
>
> Also still open from before: what the cohort actually is — stage, treatment — since I can't
> describe the dataset in a methods section without it.

### Danyial (+ Carlo) — ccRCC coverage: the DI donors

33 of our 54 sections join. 21 of ours are unannotated, and 17 of theirs are unused.

> Hi — I've joined your ccRCC annotation against the SIGMMA bank and 33 of our 54 sections
> match. Eleven of the sections in your object are DI donors — DI10, DI12 and DI13 — and no
> DI donor exists anywhere in our corpus, which only has CV1 to CV9. Are DI part of the same
> cohort, and can we ingest those Xenium runs? That would take us from 33 to 44 annotated
> sections. Separately, the 21 sections of ours with no counterpart are mostly extra serial
> sections from blocks you did annotate (e.g. we hold CV1-KID-0-FT-1-s5 alongside
> CV1-KID-0-FT-1) — no action needed, I just want to confirm those were one-section-per-block
> by design.

### Tracking

| Who | What | Sent | Chase after |
|---|---|---|---|
| cs59 | 20 DG* runs; why AX excluded; cohort description | — | — |
| Danyial / Carlo | DI donor runs; confirm one-section-per-block | — | — |
