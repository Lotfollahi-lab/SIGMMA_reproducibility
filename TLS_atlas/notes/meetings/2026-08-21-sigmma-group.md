# Meeting — SIGMMA group

**Date:** 2026-08-21 · **Present:** Mo Lotfollahi, Carlo, Yinshui, Adam, Dabin, Shadi ·
**Topic:** Shadi's Q1 / lymphoid-aggregate detection, batch correction, and the shape of the
figure

> **Source caveat.** Taken from an auto-transcript whose speaker labels are badly
> mis-attributed — most of Shadi's and Carlo's lines are lumped under "Dabin Jeong".
> Attribution below is reconstructed from content, so treat any single quote as approximate.
> The decisions are the reliable part.

---

## What Shadi presented

**1 · Q1 probe — do the SIGMMA embeddings see lymphoid aggregates?**

- Label: a tile is an aggregate if ~half or more of its cells are B / T / plasma cells,
  thresholded off the cell-type annotation. Called **aggregate, not TLS** — Mo and Carlo both
  accepted the wording explicitly (consistent with D4).
- Swept micro / meso / macro × H&E-only, ST-only, joint(concat) × linear vs non-linear.
- Result as presented: linear on H&E is weak, non-linear jumps a lot → the embeddings are
  strongly non-linear; ST-only is best; joint beats H&E alone. This is D24, restated to the
  group and accepted.
- Circularity flagged by Mo and Carlo, and conceded: the label is derived from expression, so
  ST-only winning is partly definitional.

**2 · Batch structure (ccRCC)**

- Slides separate cleanly in both H&E and ST. The ST separation is driven by the tumour
  populations; the surrounding stroma integrates well — so it is not a uniform batch effect.
- Harmony over-mixes: the lymphoid-positive cluster scatters and the real signal goes with it.
  Per-section mean-centring keeps the variance while collapsing the slide offsets.
- Shadi's own preference stated in the room was the **uncorrected** panel, on the grounds that
  the batch split there coincides with lymphoid-positive vs negative.

---

## Decisions

**A · No batch correction for the detection step.** Aggregate/TLS presence is a patient- or
section-level characteristic; if the score is robust it should be recoverable without
integration. Mo: "as long as you have a score to find it, it doesn't really matter what is
batch corrected or not."

**B · But stratify every metric by section and by patient.** Carlo: show the classifier
performs across all sections, not that it performs well on a subset. This applies to the Q1
numbers as they stand.

**C · Correction is deferred to the cross-tissue comparison, not dropped.** Once claims are
made *across* tissues, integration is needed; kNN-neighbourhood methods (BBKNN, harmony as
kNN-based) were named as the options.

**D · Pipeline shape** — Mo's restatement, Shadi confirmed:
detect aggregate-enriched tiles → subset to those regions → take micro/meso/macro embeddings
for them → aggregate → compare across tissues.

**E · External validation is the headline deliverable.** Take H&E from the Science-paper cohort
(independently TLS-annotated), map it into the embedding, and show the score recovers their
TLSs. Report an **agreement score against a random/null baseline**. If it holds, the result can
be framed as an **H&E-only TLS classifier**. Mo's framing: this is the thing that makes it
robust rather than suggestive. Directly extends D12/D14.

**F · Order of work on cell types.** Refine the B/T/plasma state definitions first → then define
which tiles are callable as TLS → then select tissues where TLS is actually expected. No TLS
claims in e.g. atopic dermatitis. One **manual curation step** in the pipeline is accepted as
necessary rather than a flaw.

**G · Second dataset: CTCL** (Stephanie's) for cross-dataset behaviour — with the objection
raised twice that a T-cell lymphoma is trivially lymphocyte-rich and therefore a poor
discriminative test. ccRCC stays the reference for where true TLS-associated tiles land.

**H · Scope of Shadi's figure: pipeline and proof of concept.** The biological discovery lives
in Adam and Carlo's figure (the big heat map, phase 2 of the PDF). Shadi to build the story
with Carlo.

---

## Action items — Shadi

- [ ] Curate the Science-paper detection-pipeline scores; currently the labels are Shadi's own
      cell-type-fraction annotation.
- [ ] Re-run the Q1 metrics **stratified per section and per patient** (decision B).
- [ ] Build the independent-cohort H&E mapping and the agreement-vs-null score (decision E).
- [ ] Bring a figure-level story — slides / Adobe file, missing panels and question marks are
      fine; Mo wants to see the chain of thought per figure.

**Timing.** Next group meeting **Thursday 2026-08-27**; Mo offered a 1:1 on Monday 2026-08-24
if texted.

---

## Points to reconcile with the existing record

- **Decision A vs Carlo's 2026-08-19 step 1.** Carlo's plan opened with "batch correction
  first, before any of this analysis". Today's decision is the opposite *for detection*. The two
  are compatible only if Carlo's step 1 is read as belonging to the cross-tissue stage
  (decision C). Worth one sentence to settle.
- **Decision A vs D24 addendum 2.** That addendum concluded harmony is the *safer* arm for the
  probe in this corpus, because sections run 0–65.8% aggregate and the section mean is
  confounded with biology. Today's room preferred the uncorrected panel. These are not
  necessarily in conflict — one is about the probe metric, one about detection — but the claim
  that "harmony destroys the signal" was accepted in the room without the confound caveat, so
  the addendum's reasoning did not get aired.
- **"Joint" in the room means concatenation**, not a fused representation — consistent with the
  D2 addendum (2026-08-20), which verified against the SIGMMA paper that no fused embedding
  exists. Nothing said today contradicts that.
- **Decision E gives D2 a concrete answer for the detection arm:** if the deliverable is an
  H&E-only classifier validated on an external cohort, the representation for that figure is
  the image embedding, with ST used to build the labels rather than to score.

---

## Elsewhere in the meeting (for context, not Shadi's work)

- Yinshui/Dabin: GBM Xeno data is from the same patients; Marta's label transfer is available.
- Dabin's retrieval benchmarks are done and should not be repeated. The novel piece is the gene
  programs and the differentiation story discussed with Omer.
- The heart-tissue mapping idea (H&E → embryo location) was judged unnecessary given the
  existing retrieval quantification.
- Adam is coordinating with Carlo on their own next steps.
