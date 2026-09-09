# CellTypist consensus analysis — full report and handoff

Written 2026-09-08/09. Everything below is measured, with the producing script named. This
file is meant to be handed to a session with no prior context.

---

## 1. The question

Three independent annotation methods exist for parts of this corpus. The scientific question:
**does voting across ~50 CellTypist models beat choosing a few biologically relevant ones?**

| | name | what it is |
|---|---|---|
| A | manual | human/curated annotation, per cohort, different vocabulary each |
| B | naive all-model | mode over all models after ontology mapping: 49 from am74's run where it covers our cells, or 48 human models run locally (CTCL) |
| C | context-aware | strict majority of models *eligible* for each category |

**Answer: B beats C in three of four cohorts and ties in the fourth.** Details in §6.

---

## 2. The three annotation sources

### A. Manual
Per cohort, owner and column in `docs/DATA_INVENTORY.tsv`. Vocabularies do not overlap
(liver 28 labels, CTCL 58, skin 92, ccRCC 24, GBM 24), which is why all comparison is done at
broad level through a shared ontology.

### B. am74's 49-model run — inherited, reused, not rerun
```
/lustre/scratch126/cellgen/lotfollahi/am74/merged_expression_from_corpus110m_commongenes/
  shard_*.h5ad                                 19 shards, obs has tissue/source_id/cell_id
  celltypist_results/shard_*_labels.csv        148 cols = cell_id + 49 x (predicted_labels,
                                               over_clustering, majority_voting), ~1.37 GB each
```
**The per-model label columns are fine. The consensus column on top of them is not**: it takes
the mode across all 147 columns including 49 `over_clustering` cluster-id columns, which is why
`celltypist_label` holds `'0'`/`'57'` and `celltypist_agreement` is 0.3333 = 49/147 everywhere.
**No probability matrix was ever saved.** We use the per-model labels and ignore the consensus.

### C. Our role-based runs — new
`celltypist_cohort_run.py`, 3–4 models per cohort, probabilities retained.
```
/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/celltypist_cohorts/<cohort>.parquet
```
8 cohorts, 31,341,743 cells. All normalised identically: counts → CP10K → log1p.

---

## 3. Joins — the hard part

am74's cell ids (`1002_batch68_0`) are not ours, and his liver/kidney/brain/pancreas cells come
from raw instrument runs, not the QC'd objects our manual labels sit on. Two join routes:

**By section name.** `source_id` embeds our section name inside the instrument-run filename:
`output-XETG00335__0045536__DF3-LIV-0-FFPE-1-S1i__20250428__104112.h5ad` → `DF3-LIV-0-FFPE-1-S1i`.
Parsing this correctly gives **100 sections, 20,632,810 cells** across liver (32/32), pancreas
(21/21), kidney (41/83), brain (4/10), lung (2/3). An earlier report of "45 sections, 4.7M
cells" was wrong — a parser bug, not a property of the data.

**By expression fingerprint.** For cell-level joins, hash the SET of genes non-zero in a cell
over genes common to both objects. Any monotone transform (his log1pnorm, our counts) preserves
it. Measured collision rate inside our objects: **0.00%**. Implemented in `celltypist_naive.py`.

| cohort | join rate |
|---|---|
| renal cell carcinoma | 3,062,872 (99.8%) |
| lung | 1,432,981 (100.0%) |
| skin | 755,790 (93.7%) |
| liver | 8,254,171 (91.0%) |
| glioblastoma | 2,171,309 (71.0%) |

**Two negative results, both proven rather than assumed:**
- **CTCL is absent from am74's run.** 0 of 3,124,832 fingerprints match. Not "names didn't
  match" — the cells are not there. CTCL can never have annotation B.
- **am74's unnamed `skin` bucket IS our skin.** 857,611 fingerprint matches, and 0 to CTCL.
  Its 143 sources are `adata_batchN.h5ad` with `donor_id` a single wrong value (`AT15`), so no
  metadata could have resolved it.

---

## 4. Ontology — `celltypist_ontology.py`

2,871 distinct labels across 61 models mapped to 16 broad categories. **Keyed on
`(model, label)`, not `label`**, because `GC` is a germinal-centre B cell in the tonsil model
and a granule cell (neuron) in a brain model — 25,287,697 calls between them.

- `docs/CELLTYPIST_ONTOLOGY.tsv` — every (model, label) → broad, and the rule that fired
- `docs/CELLTYPIST_MODELS.tsv` — per-model scope; `immune_only` **detected** from the label
  space (no epithelial/fibroblast/endothelial class), not declared. 5 models qualify, all
  blood/PBMC, which is the correct answer and was not hand-written.
- `docs/celltypist_unmapped.tsv` — 567 labels still unmapped, ranked by cells affected

**Coverage: 85.1% of all calls map.** The remaining 15% is a long tail; the largest single
unmapped label is 0.45% of calls. 7 labels are flagged `ambiguous` and deliberately left so.

---

## 5. The two consensus rules

**All-vote (superseded):** every model votes on every category, winner needs ≥2 votes.

**Eligibility-aware (current):** a model may only count toward or against a category its label
space can express; support = votes / eligible voters; winner needs a **strict majority**.

Why it matters: in glioblastoma the voters are one brain model and two immune models. Only the
brain model has any neural class. Under all-vote the two immune models outvote it 2:1 on every
neuron and `neural/glial` is arithmetically unreachable — it never appeared once in a brain
tumour, and agreement was 7.3%. Under eligibility it rose to 28.0%.

The threshold had to be a **strict** majority: at 0.5 a 1-1 split between two eligible models
passed and was resolved by tie-break, which gave ccRCC zero undecided cells and a spurious 68%
disagreement. Fixing it moved ccRCC from 27.8% to 41.9%.

**Cells_Human_Tonsil is recorded but never votes**, in either rule. On a skin section it calls
4,256 B cells where `Immune_All_High` calls 516, because a tonsil atlas has nowhere to put a
keratinocyte.

---

## 6. Result — the section 20 answer

`celltypist_threeway.py`, on **18.0M cells across five cohorts**, all three annotations on
identical cells. CTCL was added by running all 48 human models ourselves
(`--models all_human`), which is the only way to get it: am74's run contains zero CTCL cells.

| cohort | tissue model available to the context rule | B: naive | C: context | margin |
|---|---|---|---|---|
| glioblastoma | `Developing_Human_Brain`, only **389 genes matched** | **79.2%** | 57.6% | naive +21.6 |
| renal cell carcinoma | **none exists** | **55.6%** | 43.1% | naive +12.5 |
| liver | `Healthy_Human_Liver`, only **17 labels** | **62.3%** | 50.5% | naive +11.8 |
| CTCL | `Adult_Human_Skin`, 34 labels, 4,994-gene panel | **65.5%** | 63.9% | naive +1.6 |
| skin | `Adult_Human_Skin`, same | 71.1% | **71.5%** | context +0.4 |

**The conclusion is not "diversity beats selection". It is that context-aware selection is only
as good as the tissue model available.** The margin tracks tissue-model quality almost
monotonically: it ties or loses narrowly where a genuinely good tissue model exists (skin,
CTCL, both `Adult_Human_Skin`), and loses badly where the model is gene-poor (glioblastoma,
389 genes), shallow (liver, 17 labels), or absent (ccRCC). For most tissues no good model
exists, which is why naive wins in aggregate.

Sanity check on the CTCL run: the naive vote, from 48 models never told what tissue they were
looking at, calls **1,610,141 cells T** — 42% of a T-cell lymphoma at broad level.

**But the naive vote is diffuse and well calibrated.** Median vote fraction 0.24–0.26, median
entropy ~2.9 bits, yet agreement rises from ~27% at vote fraction 0.15 to **>95% above 0.5**.
So `celltypist_allmodels_vote_fraction` is a usable confidence filter even though the method is
biologically blind. This is the most actionable finding for downstream work.

Figure: `figures_annot/fig6_threeway.pdf`.

**Caveats.** Agreement with manual is not accuracy; manual is another fallible method. And the
context-aware rule used only 3–4 models per cohort, which is a weak version of the idea — a
fairer test would give it 10–15 relevant models. The demonstrated result is that *a 3-model
curated consensus loses to a 49-model average*, not that biological context is worthless.

---

## 7. The three named cell sets

Built by `build_consensus_sets.py` →
`/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/consensus_sets/`

| set | definition | cells |
|---|---|---|
| **`CONSENSUS_CORE`** | 3 annotations present, ≥2 agree | 9,079,190 (29.0%) |
| **`CONSENSUS_EXTENDED`** | ≥2 annotations present, ≥2 agree (strict superset) | 13,578,043 (43.3%) |
| **`CONSENSUS_USABLE`** | every cell with a manual label, plus every cell with no manual label where the two CellTypist methods agree | 17,754,750 (56.6%) |

Per cohort (after CTCL's 48-model run):

| cohort | CORE | EXTENDED | USABLE |
|---|---|---|---|
| CTCL | 2,542,547 (**67.1%**) | 3,121,958 (82.4%) | 3,746,177 (98.9%) |
| liver | 3,806,676 (36.5%) | 5,574,378 (53.4%) | 7,746,239 (74.2%) |
| renal cell carcinoma | 1,258,235 (40.7%) | 1,947,259 (63.0%) | 2,932,363 (94.8%) |
| glioblastoma | 982,711 (32.1%) | 1,787,219 (58.4%) | 1,990,524 (65.1%) |
| skin | 489,021 (53.7%) | 634,720 (69.7%) | 826,938 (90.8%) |
| lung | 0 | 512,509 (31.0%) | 512,509 (31.0%) |
| adrenocortical, ovary | 0 | 0 | 0 |

CTCL has the highest core rate in the corpus at 67.1%, because it is the only cohort whose
naive annotation was produced on our own cells with no join loss at all.

`CORE` and `EXTENDED` measure agreement. **`USABLE` is the deliverable**: the working
annotation. Manual is taken as given and never overwritten; CellTypist only fills gaps. A cell
whose manual label disagrees with CellTypist is still included on its manual label, because
disagreement is a reason to flag a cell (`annotation_comparison_group` does) and not a reason
to discard a human annotation. It carries `usable_label` and `usable_source`
(`manual` / `celltypist_agreement`), so model-filled cells can always be separated out.

`USABLE` is 15,747,093 manual + 1,968,326 CellTypist-filled, so it is 89% human annotation.

**Open caveat on `USABLE`:** membership currently requires the manual label to MAP to the broad
ontology, not merely to exist. Glioblastoma's tumour-state labels (`AC-progenitor-like`,
`Hypoxic`, `OPC-NPC-like`) map to `other`, so ~1.59M annotated GBM cells and ~1.15M liver cells
sit outside the set despite being annotated. Including any cell with a manual label, using
`manual_celltype` verbatim, would add roughly 2.7M cells. Not yet decided.

Per-cell columns: `cell_id`, `section`, `cohort`, `manual_broad`,
`celltypist_allmodels_broad`, `celltypist_context_broad`, `consensus_broad`, `n_agree`,
`n_annotations`, `in_consensus_core`, `in_consensus_extended`, `set_membership`.

`consensus_broad` holds the agreed label, so these are usable as an annotation, not just a
filter. Cells in neither set are kept with `set_membership='none'` so denominators stay honest.

Adrenocortical and pediatric ovary can enter neither set: one annotation each, and agreement is
undefined with a single opinion.

---

---

## 8. Figures

All in `docs/figures/`, PNG and vector PDF (Type 42 fonts, editable text). The producing
script is named for each. Every number in them is measured; none is illustrative.

### Figure 1 — corpus size and manual annotation
`annot_figures.py` → `fig1_manual_annotation.pdf`

![Figure 1](figures/fig1_manual_annotation.png)

One bar per cohort: bar length is corpus size, the filled part is the annotated fraction.
`≥100%` marks cohorts whose annotation object is not nested in our corpus. Panels B and C
separate two things that get conflated: skin has the deepest vocabulary in the corpus
(92 labels) and 80 B cells, while liver has 28 labels and a real B compartment.

### Figure 2 — the CellTypist landscape
`annot_figures.py` → `fig2_celltypist.pdf`

![Figure 2](figures/fig2_celltypist.png)

Panel A is am74's inherited run, hatched because the labels do not decode. Panel C is the
model-to-cohort assignment by role, and carries two findings: **no kidney model exists** among
the installed models, so ccRCC has no tissue reference, and the four HEST cohorts are marked
`†` for panels below the 4,000-gene threshold.

### Figure 3 — where the two annotation sets overlap
`annot_figures.py` → `fig3_overlap.pdf`

![Figure 3](figures/fig3_overlap.png)

Manual, CellTypist and the intersection, per cohort, with the reason each failure occurred
(instrument-run names, anonymous batch names, absent from the run, public 10x sample).
**Superseded in part**: the section-name parser was later fixed and the true overlap is 100
sections / 20,632,810 cells, not the 45 / 4.7M shown here. Kept because the failure taxonomy
is still correct.

### Figure 5 — all-vote versus eligibility-aware
`fig5_agreement.py` → `fig5_agreement.pdf`

![Figure 5](figures/fig5_agreement.png)

Two voting rules on identical cells, one fixed denominator throughout (every cell in the
cohort), which is what makes the panels readable against each other. Panel B is the cost of
the eligibility fix: **66% of glioblastoma's calls rest on a single model** matching only 389
genes.

### Figure 6 — does averaging 49 models help? (the section 20 answer)
`fig6_threeway.py` → `fig6_threeway.pdf`

![Figure 6](figures/fig6_threeway.png)

The main scientific output. Panel A is the head-to-head on identical cells; panel D is the
one to read first, showing that the naive vote's confidence is **well calibrated** even though
it is biologically blind — agreement climbs from ~27% at vote fraction 0.15 to above 95% past
0.5. That makes `celltypist_allmodels_vote_fraction` a usable filter.

### The three cell sets
`fig_consensus_sets.py` → three files.

![CONSENSUS_CORE](figures/fig_consensus_core.png)

![CONSENSUS_EXTENDED](figures/fig_consensus_extended.png)

![CONSENSUS_USABLE](figures/fig_consensus_usable.png)

`CORE` and `EXTENDED` split panel A by agreement; `USABLE` splits it by **source**, because it
answers a different question: not "do the methods concur" but "what annotation do we have to
work with". Panel B of each is the cell-type composition, and doubles as a sanity check —
glioblastoma's core is 78% neural/glial, CTCL's is 41% T, lung's carries 13% plasma cells.

### Figure 7 — every dataset, and why each is or is not usable
`fig7_dataset_decisions.py` → `fig7_dataset_decisions.pdf`

![Figure 7](figures/fig7_dataset_decisions.png)

All 14 datasets, which of the three annotations exist for each, what fraction reaches each
consensus set, and the specific reason when none is reached. The right-hand column is the
point: every exclusion is a measured cause, and the causes differ from each other — a missing
annotation, a broken join, a gene panel too small, cells absent from the inherited run, or a
data embargo. Six datasets were never run at all.

### Figure 8 — gene panel per section
`panel_probe_all.py` → `panel_sizes.json` → `fig8_gene_panels.py` → `fig8_gene_panels.pdf`

![Figure 8](figures/fig8_gene_panels.png)

One dot per section, so within-cohort splits stay visible instead of being averaged away. Three
cohorts are split: lung is 4,949 genes in 2 sections and 289 in 14; glioblastoma is 4,949 in 4
and **431 in 15**; CTCL is ≥4,000 in 60 of 78. Four cohorts are uniformly small: pediatric
ovary at 477 across all 55 sections, and the four HEST sets at 272–470.

**The threshold is ours and it applies to CellTypist, not to annotation in general.** CellTypist
models are built on ~2,000-feature scRNA references and degrade when only 200–300 of those
features are on the panel — that is what produced the ovary result where 69% of the tissue was
called macrophage. A 400-gene Xenium panel is a normal panel and a person annotating from
markers can use it perfectly well. Conflating "our pipeline cannot use this" with "this is not
annotatable" would be wrong, and would have wasted a collaborator's offer to help.

Cells on a ≥4,000-gene panel, by cohort: pancreas, liver, whole embryo, ccRCC and
adrenocortical 100%; skin 96%; CTCL 88%; glioblastoma 29%; lung 13%; ovary and all four HEST
sets 0%.

**Not generated:** `fig4_annotation_state.py` exists but was never run. It was written before
the agreement analysis and superseded by figures 5 and 6; it is left in the tree rather than
deleted, but there is no `fig4` output and none is expected.

## 9. Paths

**Code** (all in `~/SIGMMA_reproducibility/TLS_atlas/`, mirrored on the farm at
`/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/`):

| script | does |
|---|---|
| `celltypist_cohorts.py` | per-cohort config: object, models, columns, panel threshold |
| `celltypist_cohort_run.py` | runs the role-based models, chunked, 3 source layouts |
| `celltypist_ontology.py` | builds the 3 ontology/model tables |
| `celltypist_agreement.py` | context consensus + manual agreement |
| `celltypist_naive.py` | naive 49-model consensus + fingerprint join |
| `celltypist_threeway.py` | the 3-way comparison |
| `build_consensus_sets.py` | the two named sets |
| `fig6_threeway.py`, `fig_consensus_sets.py`, `annot_figures.py` | figures |
| `fingerprint_skin.py`, `lung_spatial_probe*.py`, `cohort_probe.py` | diagnostics |

**Outputs** under `/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/`:
`celltypist_cohorts/`, `naive/`, `annotation_final/`, `consensus_sets/`, `figures_annot/`,
`docs/`.

**Environment:** `source /nfs/team361/zh4/Environments/sigmma2/bin/activate`.
**LSF:** `-G team361`, queue `normal` (`long` for liver-sized jobs). Peak memory measured
3–10 GB for everything except the naive liver join.

---

## 10. Known problems

1. **Lung's manual annotation is of different physical sections.** Duy's cellassign labels join
   to 390 of 1,654,988 cells (chance level). Spatial registration over all 8 dihedral
   transforms leaves 1.3% within 1 µm, median 8.3 µm. Coordinates differ by a factor of 2
   (ours appear to be in half-micron units). Our section names carry `-S6`/`-S7`; his do not.
   Panels are 341 vs 4,949 genes. **Conclusion: serial cuts from the same blocks.** Lung's
   manual is excluded in `build_consensus_sets.py` via `MANUAL_NOT_OURS`.
2. **14 of 16 lung sections are a 289-gene panel** and cannot support a CellTypist call.
   Enforced by `min_panel_genes=4000`. Lung's usable set is 2 sections, 1,654,988 cells.
3. **Pediatric ovary is unusable, and this is the clearest case of gene panel size destroying
   an annotation.** The panel is **477 genes in all 55 sections** with no variation (measured
   panel-size counter: `{477: 55}`), so unlike lung or CTCL there is no large-panel subset to
   salvage. The models matched **186, 233 and 277 features** against roughly 1,900 in every
   other cohort, i.e. 10–15% of their features. The calls are implausible on their face:

   | model | call | cells | of cohort |
   |---|---|---|---|
   | `Immune_All_High` | `Macrophages` | 4,428,112 | **69%** |
   | `Immune_All_Low` | `Double-positive thymocytes` | 2,398,256 | **38%** |
   | `Cells_Human_Tonsil` | `preMature IgG+ PC` | 1,600,099 | 25% |

   An ovary is not 69% macrophage, and double-positive thymocytes are a thymus-specific
   developmental stage. The one model that behaves is the tissue one:
   `Developing_Human_Gonads` returns `Mesenchymal_GATA2`, `Oi`, `SMCs`, `CoelEpi_LHX9_cycling`,
   which are real ovarian labels. It is then outvoted by two models that cannot tell an ovary
   from a thymus. **73% of ovary cells end with no usable call** (`other` 3,485,587 +
   `no_consensus` 1,120,945).

   Nothing failed loudly. The run finished in 273 s and produced 6,378,731 annotated cells,
   which is exactly why this is dangerous: a small panel produces confident nonsense
   uniformly rather than an error.

   There is **no manual annotation for this cohort and no known owner**, so nothing can ever
   adjudicate it. Running all 48 models would give a second opinion, but two weak methods
   agreeing is not evidence.

   **Threshold applied inconsistently, and this should be fixed.** `min_panel_genes = 4000` was
   applied to lung, dropping 14 of its 16 sections on exactly this reasoning, and the four HEST
   cohorts (272–470 genes) were excluded for it. Ovary at 477 genes fails the same rule by a
   wide margin and was run and reported alongside the others anyway. The rule should be global
   in `celltypist_cohorts.py`, and ovary flagged `low_confidence_panel` rather than left
   silently at zero in the set summaries.

   Panel sizes for reference:

   | cohort | panel sizes across sections |
   |---|---|
   | pediatric ovary | 477 in all 55 |
   | lung | 289 in 14, 4,949 in 2 |
   | CTCL | ~253 in 18, ≥4,000 in 60 |
   | adrenocortical | 4,588–4,949, all 22 |
4. **No kidney model exists** among the 61 installed, so ccRCC has no tissue reference.
5. **`Developing_Human_Brain` matches only 389 genes**, so glioblastoma's tissue reference is
   weak, and 66% of its eligibility-aware calls rest on that model alone
   (`celltypist_context_sole_source`).
6. **Glioblastoma is 10 of 19 sections** — gd11's directory holds only those 10.
7. **`immune_only` depends on ontology quality.** It fell from 8 models to 5 as mapping
   improved. The two tables must be regenerated together; `celltypist_ontology.py` does both.

---

## 11. Not done

- Marker-based sanity checks (spec §17)
- Disagreement/review table (spec §18)
- Cluster-level summaries (spec §14)
- UMAP figures (spec §19)
- The 567 unmapped labels — curation, not automation
- A fairer context-aware test with 10–15 relevant models per cohort
