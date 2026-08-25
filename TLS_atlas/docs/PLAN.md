# Plan — composition first

**Rewritten 2026-08-25** after the meeting with Carlo. The previous version of this file planned
the detect → pool → compare pipeline and treated a correct detector as the prerequisite for
everything. **That ordering is superseded — see [D28](DECISIONS.md).**

[PROJECT_PLAN.md](PROJECT_PLAN.md) remains the plan for the whole paper; this covers WP1→WP5.

## The change in one line

> Stop fixing the detector. Take its regions as candidate locations, and define what an
> aggregate **is** from the cells inside it.

D27 measured the detector calling ~42% of a slide, with regions up to 257 tiles. Correcting that
is a large piece of engineering that still would not define the object. Composition does define
it, and it is what D4 asked for: aggregate as the primary object, TLS as its organised subtype.

---

## The route

### 1 · Broad cell types
PCA over cells → neighbours → cluster → annotate from markers into T, B, plasma, myeloid,
stromal, epithelial/tumour. Manual and curated.

### 2 · States, within each type
Subset one broad type, PCA **within that subset**, cluster again. CD4 / CD8 / Treg / Tfh;
naive / GC / memory / plasmablast.

Doing PCA on the subset matters: components fitted on all cells are dominated by the differences
*between* broad types, so the variation that separates states is not in them.

### 3 · Iterate back
Re-check the broad calls with the states in hand. Cells that move between broad types on the
second pass are the ones to inspect. This loop is the step people skip and it is where the
annotation actually becomes trustworthy.

### 4 · Back up to tiles
Only once types and states exist. Micro / meso / macro, and the **360° surroundings** of each
aggregate: what is specific about the tissue that rings one.

### 5 · Composition vectors, in parallel
Represent each aggregate tile by its cell makeup, `[frac_T, frac_B, frac_plasma, ...]`, and
analyse that directly. Independent of steps 1–3 and can start immediately on ccRCC.

---

## What already exists and serves this

**The 360° surroundings are built.** Stage 2b of `pipeline_A_all_stages.ipynb` labels every tile
of a section as **core / rim / ring / background**, where `ring` is exactly the collar around an
aggregate. It currently carries embedding vectors; swapping in composition vectors is a small
change, not new machinery.

**Composition per tile is built.** `plot_section.py` and `validate_detections.py` both compute
per-tile fractions of lymphoid, B, T and plasma cells from a donated annotation.

**Cell-level inspection is built.** `inspect_annotations.py` reads an h5ad backed, so listing
candidate label columns and their vocabularies on a 5M-cell object costs almost nothing.

So step 5 and the tile half of step 4 are close. The genuinely new work is steps 1–3.

---

## What gates it: the corpus

Cell-level work needs **cell-resolved** data.

| tissue | state |
|---|---|
| renal_cell_carcinoma, skin | usable now |
| CTCL | annotated by cs59, object requested 2026-08-25 |
| liver | requested from Zichen 2026-08-25 |
| glioblastoma | requested from Marta 2026-08-24 |
| pancreas | granted, but **fetal** and embargoed to 12 samples → calibration control, not a cohort |
| `hest_IDC / LUAD / PAAD / SKCM` | **probably out** — if Visium, a row is a ~55 µm spot of 1–10 cells |

**The `hest_*` question is now blocking (D8).** Those four are 225 of the 347 aggregates in the
stage 5c subset — 65% — and may be 0% of the corpus under this plan. Verify the platform first:
Xenium gives ~10⁵ irregular cells and a ~5,000 gene panel; Visium gives ~10³ points on a ~100 µm
lattice and whole transcriptome.

**Annotation requests are the critical path**, ahead of any analysis.

---

## Panel limits — settle the vocabulary before designing it

Missing from the Xenium 5K panel: **`CCL21`, `JCHAIN`, every immunoglobulin gene, `PTPRC`**.

- Plasma cells run on `MZB1` / `XBP1` / `SDC1`.
- Class switching is **not measurable**; `AICDA` is the closest proxy.
- T-zone chemokine logic runs on `CCL19` + `CXCL12` + `CXCL13` only.
- ccRCC carries only 11 of the 17 lymphoid signature genes, so scores are not strictly
  comparable across tissues.

---

## Carried over

1. **`patient_id` is 0% under cancer scope.** Only liver has IDs and cancer scope drops it, so
   nothing can be stratified by patient (decision B of D25 is unmet, blocked on dj17).
2. **The 3,432 regions used `--score score_genes`** (AUROC 0.565), not the `mean` D19 resolved to
   (0.771). Under D28 they are candidate locations only, so this matters less, but they are still
   not final.
3. **Footprints are bounding boxes, not blob masks**, so `area_px` overstates and the ring is
   blurred at the boundary.

## Parked, not deleted

Re-detection (mask + `--score mean` + p-value against a rotation null + an absolute B/T floor),
stage 5d's purity sweep, and `contrast_vs_raw.py`. These are the fallback if annotation does not
arrive. Keep them runnable.

**D27 and its addendum stand** either way: the detector calls 42% of a slide, and about half the
apparent organ specificity of aggregates is the tissue around them rather than the aggregates,
with a wider collar adding nothing.

---

## Order of work

1. **Run the D8 platform check.** Decides whether four of eight tissues are in or out. Cheap.
2. **Chase CTCL and liver** after 2026-09-01; glioblastoma after 08-31. Critical path.
3. **Start step 1 on ccRCC now.** Annotation is in hand. Building the workflow and settling the
   marker vocabulary on one tissue means the others are an application, not a design exercise.
4. **Step 5 on ccRCC in parallel** — composition vectors need no new annotation.
5. Steps 2 and 3 as the corpus fills, then step 4.
