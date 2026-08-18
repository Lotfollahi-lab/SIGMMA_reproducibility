# Cross-organ lymphoid aggregation in the SIGMMA embedding — project plan

**Status:** started 2026-08-14 · owner: Shadi (ss69) · repo: `TLS_atlas/`
**One-line aim:** use SIGMMA's joint embedding to show that lymphoid aggregation is a
*conserved, coordinated* tissue process across organs and disease contexts — not an
organ-specific one — and name the cell populations and genes that coordinate it.

Related reviews: PMID **37699391**, PMID **34990248** (read before writing WP4's
TLS-vs-aggregate definition; they set the field's vocabulary).

---

## The claim we are trying to earn

> Across N organs and three contexts — **development, chronic inflammation and cancer** —
> lymphoid aggregates occupy a shared region of the SIGMMA joint embedding. Their k-nearest
> neighbours in that embedding are enriched for the same non-lymphoid niche
> (stroma/vessel/epithelial state X) regardless of organ or context, and that niche
> expresses a recurrent gene programme. Therefore aggregation is coordinated by a conserved
> tissue process that SIGMMA — and not organ-by-organ analysis — makes visible.

**The primary object is the lymphoid aggregate, not the TLS** (Carlo, 2026-08-14; see D4).
TLS has a strict meaning and belongs to cancer and chronic inflammation — not to atopic
dermatitis, psoriasis, developing tissue or embryo. So *lymphoid aggregate* is the umbrella,
and *TLS* is the graded, organised subtype at one end of the spectrum. This is why the corpus
being 71% non-malignant is an asset rather than a liability: three contexts deploying one
programme is a stronger claim than "TLS in cancers resemble each other".

Every work package below exists to make one clause of that sentence defensible. If a WP
stops serving a clause, cut it.

---

## What already exists (do not rebuild)

The `TLS_atlas/` pipeline (see [README](../README.md)) already delivers, at **patch/tile
level**:

| Stage | Output | Level |
|---|---|---|
| `build_corpus_sections.py` | `corpus_sections.csv` | section |
| `extract_ctcl_acc_bank.py` | `bank/{tissue}.h5` (CTCL, ACC) | 256px tile |
| `detect_tls_section.py` | `detections/{section}.parquet` | TLS instance |
| `subtype_tls_section.py` | `subtypes/{section}.parquet` (E/P/S-TLS) | TLS instance |
| `assemble_tls_anndata.py` | `anndata/{section}_{tiles,pooled}.h5ad` | tile / TLS |
| `TLS_umap_analysis_all_tissues.ipynb` | `tls_pooled_umap_all.h5ad` + UMAPs | TLS |

**The gap:** everything above is tile-level and signature-based. This project needs a
**cell-level** axis (B/T annotation and states) and a **neighbourhood** axis (kNN in the
joint embedding). Those are new stages 6–10, not rewrites of 1–5.

---

## Two phases — validate, then extend

Reframed 2026-08-14 (see D12, D14). Colleagues' published work on these same datasets —
MintFlow for ccRCC, Steele et al. for skin — derived their structures **without** SIGMMA, so
they are an external gold standard rather than competing analysis.

> **Phase A — validation.** Does the SIGMMA joint embedding recover structures experts defined
> independently? Ground truth: MintFlow's ccRCC TLS and its T cell states; Steele et al.'s 26
> skin niches. Tests V1–V6 in D14, including baselines (joint vs image-only vs ST-only vs
> pseudobulk vs composition) — without those there is no validation, only a demonstration.
> **Uses data already on disk. Blocked only on D2.**
>
> **Phase B — extension.** The 12 tissues nobody has labelled; cross-organ retrieval; liver and
> lung; the conserved programme. This is where the novel claim lives.

WP4 shrinks accordingly: where MintFlow and Steele et al. have labelled structures, use theirs;
build a caller only for tissues nobody has annotated.

**Critical path is now the section-ID join** — those papers label *cells*, SIGMMA embeds
*256px tiles*, so validation needs cells → tiles → bank rows. Answerable today, blocks Phase A.

## Work packages

Dependencies: WP0 → WP1 → WP2 → WP3. WP4 → WP5 → WP6. WP4 needs WP1 **only** for the
composition-based aggregate definition; a signature-based v0 already exists, so
**WP4/WP5 can start today while WP0 is blocked on collaborators.** Start there.

### WP0 — Acquire and harmonise external annotations `[BLOCKING · start now]`

Goal: one table per tissue mapping `section_id, cell_id → author_label`, with provenance.

- Owner asks tracked in [DATA_INVENTORY.tsv](DATA_INVENTORY.tsv); draft messages in
  [DATA_REQUESTS.md](DATA_REQUESTS.md).
- For each dataset record: label column name, ontology used, granularity, whether B/T
  subsets are resolved or collapsed to "lymphocyte", QC/filtering already applied,
  and the exact object path on lustre.
- New code: `ingest_annotations.py` → `annotations/{tissue}.parquet`
  (columns: `section, cell_id, author_label, author_level, source_path, source_date`).
- **DoD:** every tissue in scope has either a parquet in `annotations/` or an explicit
  "manual annotation required" row in the inventory with a named owner and date.
- **Checkpoint (not part of the first ask):** credit and any embargo/consortium constraint
  must be settled with each data owner **before their tissue appears in a figure**. Left out
  of the initial request on purpose — it lands better as a conversation and isn't blocking —
  but it is not optional, and leaving it to submission is how it goes wrong.
- **Risk:** five people, five ontologies, five granularities. Do not start WP1 by
  eyeballing them — build the crosswalk table (WP1) first.

### WP1 — Harmonised B/T cell annotation across organs

Goal: one controlled vocabulary applied to every cell in every section.

- Three-level scheme, fixed now and never changed silently:
  `level1` lineage (B / T / NK / myeloid / stromal / epithelial / other) →
  `level2` subset (e.g. naive-B, GC-B, memory-B, plasma; CD4-T, CD8-T, Treg, Tfh) →
  `level3` state (see WP2).
- New code: `harmonise_labels.py` + a hand-curated
  `label_crosswalk.tsv` (author_label → level1/level2). The crosswalk is a
  **reviewed data file**, not logic buried in a script.
- Sections with no external annotation (lung, ACC, and any gaps) get transfer
  annotation from the annotated tissues, flagged `annotation_source=transferred` and
  never mixed with `curated` in a figure without showing the split.
- **DoD:** `annotations_harmonised.parquet` covering all in-scope sections;
  a confusion/coverage table of author_label × level2 per tissue; % cells unassigned
  reported per tissue.
- **Risk (large):** Xenium panels differ across organs. The shared gene space may be
  too small to resolve B/T *states* everywhere. **Compute the panel intersection before
  WP2** and put the number in DECISIONS.md — it caps what level3 can claim.

### WP2 — Define B and T cell states

Goal: data-driven states within the B and T compartments, comparable across organs.

- Subset to level1 ∈ {B, T} → integrate over `tissue`/`disease` (harmony, same recipe
  as the existing notebook) → cluster → annotate states from marker genes.
- Report each state's marker set, its cross-organ prevalence, and whether it survives
  leave-one-organ-out (a state present in one organ only is not a conserved state).
- New code: `6_bt_states.ipynb` → `bt_states.h5ad`, `bt_state_markers.csv`.
- **DoD:** a named state set with markers, plus the leave-one-organ-out stability table.

### WP3 — State organisation and co-occurrence

Goal: the hierarchy of B/T states and which states co-occur in the same tissue region.

- Hierarchical clustering of states on mean expression (dendrogram = "organisation").
- Co-occurrence computed at **aggregate level**, not section level (see D5), as
  state × state correlation of per-aggregate proportions, with patient as the
  grouping unit for significance.
- New code: `7_state_hierarchy_cooccurrence.ipynb`.
- **DoD:** dendrogram + co-occurrence heatmap; explicit statement of the unit of
  observation and how patient-level non-independence was handled.

### WP4 — Call lymphoid aggregates / TLS-like regions from composition

Goal: replace the signature-score definition with a composition-based one that
distinguishes *lymphoid aggregate* from *TLS-like* from *mature TLS*.

- v0 (available now): existing `detections/` + `subtypes/` (E/P/S-TLS).
- v1 (after WP1): re-call using B/T density and B-zone/T-zone organisation; grade by
  the review criteria (PMID 37699391 / 34990248) — aggregate → primary follicle-like →
  GC-containing.
- New code: `call_aggregates.py` → `aggregates/{section}.parquet`, superseding
  `detections/` but keeping the same schema so downstream code is untouched.
- **DoD:** every aggregate carries `grade`, `n_B`, `n_T`, `B:T ratio`, `zonation_score`,
  and agreement (or documented disagreement) with the YOLO E/P/S call.
- **Validation, not filtering:** check the caller against the per-tissue expectation table in
  D4. `whole_embryo` must yield no TLS-grade calls; skin (AD/Pso) should yield aggregates but
  not TLS; the documented-TLS cancers should yield TLS. Failing those is a caller bug.
- **CTCL needs special handling before it counts at all.** It is a T cell lymphoma and the
  second-largest tissue (375 detections), so a lymphoid-signature caller finds the *tumour*.
  Malignant and reactive T cells must be separated in WP1 before any CTCL region is called an
  aggregate. The same caution applies in reverse to glioblastoma, which is immune-cold — 96
  detections there are more likely artefact than organisation.

### WP5 — Where aggregates land in the joint SIGMMA embedding + kNN `[start now]`

Goal: the paper's central figure.

- **Resolve D2 first** — "joint embedding" is currently ambiguous in the code (the
  bank stores `st_emb_*` and `image_emb_*` separately, and the existing notebook uses
  ST-macro only). Nothing here is meaningful until that is pinned down.
- Embed all tiles (aggregate and non-aggregate) → locate aggregate tiles → for each,
  take k nearest neighbours in the joint space, excluding same-section neighbours
  (otherwise you rediscover spatial autocorrelation, not conservation).
- Report the cross-organ neighbour fraction against a section-shuffled null.
- New code: `8_aggregates_in_joint_embedding.ipynb`,
  `knn_neighbourhood.py` → `knn_neighbours.parquet`.
- **DoD:** aggregate tiles are shown to co-locate across organs *beyond* the null, or
  they are not — either result is reportable, and the null is defined before looking.

### WP6 — The conserved coordination programme

Goal: name the populations and genes.

- Annotate kNN neighbours by cell composition (from WP1) → which non-lymphoid
  populations recur next to aggregates in *every* organ.
- Differential expression: neighbour tiles vs matched non-neighbour tiles of the same
  cell composition, tested per organ then meta-analysed — a gene is "conserved" only if
  it holds in ≥ k organs, not if it's driven by one.
- New code: `9_conserved_programme.ipynb` → `conserved_markers.csv`.
- **DoD:** a ranked, cross-organ-replicated gene programme with per-organ effect sizes
  shown, not pooled away.
- **Hard limit to state in the paper:** Xenium is a targeted panel (~250–500 of ~20,000
  genes). We can only find markers someone already chose to put on a panel, and because
  panels differ across organs the searchable space is the *intersection*. Say this
  explicitly rather than letting a reviewer say it.

### WP7 — Figures and writing

- One directory per figure under `plots/`, one script per panel, no manual edits.
- Figure 1 corpus/QC · Fig 2 B/T states · Fig 3 hierarchy+co-occurrence ·
  Fig 4 aggregates in joint embedding + kNN · Fig 5 conserved programme.

---

## Open decisions — resolve these before the WP that depends on them

Tracked with rationale in [DECISIONS.md](DECISIONS.md). Summary:

| # | Decision | Blocks | Recommendation |
|---|---|---|---|
| D1 | Tissue scope: 8 cancer tissues or all 14 incl. non-malignant? | WP0, everything | **All 14.** The claim is cross-organ *and* cross-disease-context; non-malignant liver/lung/pancreas/skin and whole_embryo are the controls that make "conserved" mean something. Requires relaxing `cancer_tissues` in `tls_common.py`. |
| D2 | What is "the joint SIGMMA embedding"? | WP5, WP6 | Ask dj16. Options: concat of `st_emb`/`image_emb`, the model's fused representation, or the contrastive-aligned space. Pick one, record it, never mix. |
| D3 | Label vocabulary and ontology | WP1 | Fixed 3-level scheme above, anchored to Cell Ontology where a term exists. |
| D4 | Aggregate vs TLS-like vs mature TLS definition | WP4 | Composition-based, graded per the two reviews. Keep the signature-based call as a comparator, not the definition. |
| D5 | Unit of observation for co-occurrence | WP3 | Per aggregate, with section as covariate and patient as the grouping unit. |
| D6 | Which scale (micro/meso/macro) for neighbourhood? | WP5 | Macro matches the existing bank and TLS size; justify explicitly rather than by inheritance. |

---

## Known hazards in the existing code (read before re-running anything)

1. **Corpus scope mismatch.** `build_corpus_sections.py` restricts to
   `tls_common.cancer_tissues` (8 tissues), but `TLS_umap_analysis_all_tissues.ipynb`
   loads *every* pooled h5ad and the README says the pooled set spans 14 tissues. The
   `anndata/` directory therefore contains sections the current `corpus_sections.csv`
   does not list. Re-running the corpus builder as-is would silently shrink the corpus.
   Resolve D1 first, then rebuild once.
2. **`--idx` is a positional index** into `corpus_sections.csv`. Any change to the
   corpus renumbers every array job. Outputs are keyed by section name so old files
   survive, but a partial array re-run will hit different sections than you intend.
   After any corpus rebuild, re-run arrays over the full range or re-derive indices.
3. **README paths are stale** — it refers to `tls_common.py` and
   `ctcl_acc_retrieval_sigmma.yaml`; the files are flat in `TLS_atlas/`.
4. **Detection is ST-only by design** (HookNet H&E head does not transfer to Sanger
   post-stain H&E, validated 2026-07). Do not reintroduce the H&E detection path.
5. `assemble_tls_anndata.py` pools **ST-macro** embeddings only — this is *not* the
   joint embedding (see D2), so the existing UMAP does not yet answer WP5.

---

## Weekly rhythm

- Monday: update [LOG.md](LOG.md) — what moved, what is blocked, what is being asked of whom.
- Chase any WP0 request with no reply after 5 working days.
- Nothing enters a figure without a DoD tick above it.
