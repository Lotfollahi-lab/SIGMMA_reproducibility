# Status — updated 2026-09-09

## Where I am
The CellTypist consensus analysis is done and written up in
`docs/CELLTYPIST_ANALYSIS_REPORT.md`. Eight cohorts annotated with role-based models
(31,341,743 cells, probabilities kept); am74's 49-model predictions recovered and joined by
expression fingerprint rather than rerun. The headline result answers the question that was
asked and reverses my working assumption: **a naive vote over all 49 models matches the manual
annotation better than a curated 3-model consensus** in three of four cohorts (glioblastoma
79.2 vs 57.6, liver 62.3 vs 50.5, ccRCC 55.6 vs 43.1, skin 71.1 vs 71.5), on 14,244,142 cells
compared on identical cells. The naive vote is diffuse but well calibrated, so its vote
fraction is a usable confidence filter.

Two named cell sets are built for downstream use: `CONSENSUS_CORE` (3 annotations, ≥2 agree)
and `CONSENSUS_EXTENDED` (≥2 annotations, ≥2 agree), in
`/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/consensus_sets/`.

Separately, liver was re-measured from Zichen's corrected object and is now the **fourth**
cohort with a usable B compartment: 28 labels, 53,751 B cells and 147,507 plasma cells,
34 patients, and an internal `normal` group of 217,669 cells.

## Next step
Run the marker sanity checks and the disagreement/review table from the spec (§17, §18), then
the cluster summaries and UMAPs (§14, §19).

## Open questions
- Is the naive-beats-context result a property of model diversity, or of my context rule using
  only 3–4 models? A fairer test with 10–15 relevant models per cohort would separate these.
- ccRCC has 23% of cells where both CellTypist methods agree against the manual annotation.
  Which is wrong there has not been checked.
- The 567 unmapped ontology labels (15% of calls) are a curation job, not an automation one.

## Blocked on
- **Duy Pham (dp26)** — whether his lung cellassign sections are the same physical cuts as our
  `-S6`/`-S7`. Evidence says serial sections, so his annotation cannot be transferred cell by
  cell. Draft message ready.
- **Zichen (zh4)** — liver object has 41 sections against our 40, and `leiden_sub` reports 93
  clusters against `leiden_scVI`'s 81 with identical top counts.
- **Ciro (cs59)** — CTCL cohort metadata: stage, treatment.
