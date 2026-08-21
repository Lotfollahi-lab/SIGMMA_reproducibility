# Plan — the detect → pool → compare pipeline

**Written 2026-08-21**, from the SIGMMA group meeting of the same day
([notes/meetings/2026-08-21-sigmma-group.md](../notes/meetings/2026-08-21-sigmma-group.md)).

This is the concrete build plan for one arm of the project: Mo's pipeline shape, agreed in the
meeting. [PROJECT_PLAN.md](PROJECT_PLAN.md) remains the plan for the whole paper; this covers
WP4→WP5 only. Decisions here are provisional until promoted into
[DECISIONS.md](DECISIONS.md).

The shape, as agreed:

> detect aggregate-enriched tiles → subset to those regions → pull micro/meso/macro
> embeddings → aggregate → compare across tissues

Three of the four stages already exist in this repo. What is missing is one scoring pass, one
pooling variant, and one metric.

---

## Background in one paragraph

Slides are cut into a grid of tiles, each 128 µm across. A lymphoid aggregate is 100–500 µm, so
it covers roughly 1–4 tiles. "Detecting" means scoring every tile, then gluing neighbouring
high-scoring tiles into blobs and calling each blob one aggregate. The scoring is the only part
that varies; the smoothing, thresholding and gluing are the same either way.

---

## Stage 1 · Detect

Two detectors, and their disagreement is itself the result.

**A — the gene detector. Exists, already run corpus-wide.**
`detect_tls_section.py`: score each cell on the lymphoid marker list → average onto a 16 µm grid
→ smooth → KMeans → keep the top cluster → connected components → drop blobs under 10,000 µm².
Output: the ~3,432 regions in `detections/*.parquet`. Accurate, because it reads the thing that
defines an aggregate. **Cannot run without spatial transcriptomics.**

**B — the image detector. Does not exist yet.**
Train the Q1 boosting model on `image_emb_*` using A's calls as labels, then apply it to every
tile of a section to get a per-tile probability, and push that through the same post-processing.
Less accurate (~0.76 vs ~0.94) but needs **only the H&E image**.

**Why B, given A is better.** The Science-paper cohort has hand-marked TLSs in patients we have
never seen — the strongest evidence available — but we have their images, not their expression.
Only B can run there. A teaches B; B travels.

**The one real code change.** Everything downstream is region-driven: `assemble_tls_anndata.py`
fetches only tiles inside a known box. Detection needs the opposite — score *every* tile of a
section. `Bank.__init__` already indexes `(section, x, y)`, so add `Bank.fetch_section()`
alongside `fetch()`.

## Stage 2 · Subset

Nothing to build. `tc.snap_tiles()` already turns a region's box into tile coordinates.

## Stage 3 · Pull micro / meso / macro

Nothing to build. **These are not three tile sizes** — the grid is always 256 px = 128 µm; they
are three outputs of one multi-scale encoder over the same pixels. `assemble_tls_anndata.py`
already fetches all six `{st,image}_emb_{micro,meso,macro}` in one pass into `.obsm`. The open
question is which scale resolves an aggregate, not how to get them.

## Stage 4 · Summarise each aggregate as one thing

Currently a plain element-wise mean over the region's tiles. Two problems with that, both
bigger than the choice of averaging function.

**Problem 1 — it averages in background.** The parquet stores only each blob's *bounding box*.
For an L-shaped or diagonal aggregate the box covers tiles the detector never called, and they
are pooled in as if they were aggregate. The more irregular the shape, the more the vector is
diluted toward generic tissue. Fix in the *detector*: write the blob mask, or a per-tile overlap
fraction, and pool only tiles whose centre is inside.

**Problem 2 — one tile and forty tiles are not the same object.** The size floor is 10,000 µm²,
which is *smaller than a single 16,400 µm² tile*, while large aggregates span dozens. Do not fix
this by pooling differently — keep the size (`n_tiles`, `area_px` are already in `obs`) and check
that any cross-tissue result is not just small-vs-large sorting itself.

**A useful accident.** Bank vectors are L2-normalised. Averaging unit vectors that agree gives a
result of length ≈1; vectors that disagree partly cancel and give a short one. **So the pooled
vector's length is a free heterogeneity score** — tidy follicle vs diffuse infiltrate. Store it,
then **re-normalise before any kNN or UMAP**, or neighbours get chosen by internal messiness
rather than identity. The code currently does neither.

**What to store per aggregate:** `core` (mean over interior tiles, re-normalised) · `border`
(mean over rim tiles) · `spread` (the pre-normalisation norm) · plus `n_tiles`, `area_px`.

`border` is the interesting one and is D15's Q3 — it is the niche, and it is exactly what a mean
over the whole blob destroys. Its follow-up: a tile that looks like a border but has no aggregate
beside it is a candidate site where one is **forming**.

Skip max-pooling (throws away shape, one odd tile dominates) and learned/attention pooling (a
second model trained on a few thousand aggregates, for a small gain and another thing to defend).

## Stage 5 · Compare across tissues

`TLS_umap_analysis_all_tissues.ipynb` currently runs harmony over `disease`, and `disease` ==
`tissue` (D10). **Correcting out organ and then reporting that organs mix is circular** — the D15
trap, and what the meeting's "no correction at detection" decision is about.

- **Correction:** run uncorrected as the honest test (batch works *against* a conservation claim,
  so surviving uncorrected is the strong result), or correct on patient/section **within** tissue.
  Never on disease or tissue.
- **Metric:** "the UMAP looks mixed" is not a result. Use D15's Q2 — for each aggregate, kNN
  **excluding its own section and its own patient**, report the fraction of neighbours from a
  different tissue against a label-shuffled null.

---

## Problems to fix, in one list

1. **Patient leakage in Q1.** `q1_separability.py:211` groups folds by *section*. A patient with
   two sections is trained on and tested on. Carlo asked for section *and patient*; patient is
   the missing one. `patient_id` is already carried through. Fold count may collapse enough that
   pooled AUROC is the only defensible statistic — which D24 addendum 3 concluded anyway.
2. **Bounding box, not mask** (stage 4, problem 1). Border tiles are ill-defined from a box, so
   this must be fixed before border/core pooling is worth writing.
3. **No norm recorded, no re-normalisation** after pooling (stage 4).
4. **Harmony over `disease`** in the all-tissues notebook (stage 5).
5. **Carlo's step 5 still open** from 2026-08-19: the tile clusters have never been examined
   *unsupervised*. Q1 answers it supervised. Offered repeatedly, never picked up.

## Decisions carried in from the meeting

| | |
|---|---|
| **A** | No batch correction during detection. |
| **B** | Stratify every metric by section **and patient**. |
| **C** | Correction is deferred to the cross-tissue stage, not dropped. |
| **E** | External validation on the Science cohort, scored against a null, is the headline. |
| **F** | Cell-type definitions first, then TLS-callable tiles, then tissue selection. One manual curation step is accepted. |
| **H** | This figure is pipeline and proof of concept; the discovery lives in Adam and Carlo's. |

## Order of work

1. **Re-run Q1 grouped by patient.** Cheap, and it either holds or everything below needs
   rethinking first.
2. **Write the blob mask** into the detector output (unblocks 3 and 5).
3. **Add `Bank.fetch_section` and detector B**; measure A-vs-B agreement on ccRCC, where both run.
4. **Apply B to the Science cohort's H&E** → agreement vs their annotation vs null. *This is the
   figure.*
5. **Border/core pooling and the cross-tissue kNN metric** — and Carlo's unsupervised clustering,
   which belongs here.

Steps 1–4 are decisions B and E. Nothing in step 5 is worth building before step 1 holds.
