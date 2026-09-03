# What data we actually have, measured 2026-09-02

Supersedes the 2026-08-14 version. Built from `count_cells.py`, `slide_inventory.py`,
`manual_labels_by_tissue.py` and `celltypist_by_tissue.py` over the 14-tissue index
(`corpus_sections_all.csv`, D29). Ownership and request status live in
[DATA_INVENTORY.tsv](DATA_INVENTORY.tsv); cohort context in
[cohort_background.tsv](cohort_background.tsv).

**450 sections · 14 tissues · 76.3M cells**, every section with a resolvable H&E and
expression path.

| tissue | sections | cells | manual annot | % | CellTypist | % | manual source |
|---|---|---|---|---|---|---|---|
| pancreas | 51 | 20,056,774 | — | — | 4,550,363 | 23% | fetal, 12-sample embargo |
| lung | 16 | 12,392,549 | 28,335,185 | 229%! | 1,951,596 | 16% | cellassign, 38 labels |
| liver | 40 | 10,077,413 | 462,048 | 5% | 9,727,756 | 97% | L1_annot only, Immune vs nothing |
| whole_embryo | 20 | 7,682,438 | — | — | 7,720,260 | 100%! | none |
| pediatric_ovary | 55 | 6,378,731 | — | — | 1,553,979 | 24% | none, owner unknown |
| glioblastoma | 19 | 6,375,063 | 1,749,542 | 27% | 3,443,886 | 54% | label transfer, 24 labels |
| renal_cell_carcinoma | 54 | 4,543,275 | 2,476,918 | 55% | 7,966,316 | 175%! | manual, 24 labels |
| CTCL | 78 | 2,926,601 | 3,788,850 | 129%! | — | — | `majority_reference`, 58 labels |
| adrenocortical | 22 | 2,020,107 | 472,111 | 23% | — | — | broad, 5 labels |
| hest_IDC | 4 | 1,727,997 | — | — | 569,435 | 33% | public, no annotation |
| skin | 84 | 1,170,102 | 439,793 | 38% | 2,266,732 | 194%! | manual, 92 labels |
| hest_PAAD | 3 | 513,237 | — | — | — | — | public, no annotation |
| hest_LUAD | 2 | 305,495 | — | — | — | — | public, no annotation |
| hest_SKCM | 2 | 192,628 | — | — | — | — | public, no annotation |

`!` marks a percentage above 100%, which is the whole problem — see below.

## The percentages cannot be taken at face value

Three of them exceed 100%, and that is not rounding. **Neither annotation set is a subset
of our corpus**, so a per-tissue ratio compares two different populations:

- **lung**: the cellassign file holds 28.3M cells over 28 samples; our lung is 12.4M over 16
  sections. Their samples are larger units than our sections, so the file covers cells we do
  not have.
- **kidney**: CellTypist has 7.97M against our 4.54M in ccRCC.
- **skin**: CellTypist's single `skin` value (2.27M) spans both our skin (1.17M) and CTCL
  (2.93M), which cannot be separated by tissue name alone.
- **pancreas**: CellTypist has 4.55M against our 20.06M, so there it is a fraction.
- **CTCL**: 3.79M against our 2.93M, and this one is *understood*. `sample_id` has exactly
  78 levels matching our 78 sections and `disease` is single-valued `MF`, so the gap is our
  own QC filtering, not a different population. `filtered`, `passed_qc` and `qc_status`
  reconcile it. This is the one percentage above 100% that is not a warning.

The two corpora **overlap partially in both directions**. Until there is a cell-level join,
the honest statement is 'an annotation exists for this tissue', not a percentage.

## What can be said now

| | |
|---|---|
| annotation in hand and usable | ccRCC, lung, **CTCL** |
| annotation in hand, no B compartment | skin (80 B cells in 910,640) |
| annotation in hand, B unresolved | adrenocortical (single `Lymphoid` class), glioblastoma (tumour-state labels), liver (`L1_annot` Immune only) |
| no annotation at all | pancreas, pediatric_ovary, whole_embryo, four public HEST sets |

## What blocks the manual-versus-CellTypist comparison

Two things, and both are needed before a single cell can be compared:

1. **The CellTypist labels do not decode.** `celltypist_label` holds digit strings ('0',
   '16', '57'), and the vocabulary they index is not in the label csv. Where it lives is
   still unknown — possibly `uns`, possibly only in am74's script.
2. **No cell-level join exists.** Their ids read `1002_batch68_8593`; ours are Xenium ids
   like `hmanicld-1`. The annotated shards do carry `cell`, `donor_id`, `source_id` and
   `dataset_batch` in obs, so a join is probably recoverable — but it has not been tested.

Until both are settled, 'do manual and CellTypist agree' cannot be answered, and neither can
'are they even the same cells'. Those are the two next steps, in that order.

## Liver, settled 2026-09-02

Checked through anndata, not our own reader. `L3_annot` and `L2_annot` each hold exactly one
category, 'Low quality', across all 1,809,727 cells, and `uns['L3_annot_colors']` holds
exactly one colour. The palette matching the column means the labels were never written into
this file rather than lost on save.

What is usable is one level up:

| `L1_annot` | cells |
|---|---|
| Low quality | 1,347,679 |
| Immune | 462,046 |
| Lymphoid | 2 |

So liver has a **coarse immune compartment and no B/T split**. That is enough to place immune
cells inside detected aggregates, and not enough for the B-compartment claim in D30.

`leiden_L3` survives with **66 clusters** and `leiden_sub` with 41, so the clustering the
labels were attached to is intact. Asked Zichen for the 66-row cluster-to-label mapping,
which is a far smaller favour than re-exporting the object.

## CTCL, measured 2026-09-03

Ciro's zarr arrived as an h5ad in our own space. **MF is mycosis fungoides**, the commonest
variant of CTCL and a T-cell lymphoma of the skin, so the working expectation was a T-rich
vocabulary with no B compartment. That expectation was wrong.

Cell types live in **`majority_reference`, 58 levels**, Lloyd Steele's skin atlas vocabulary.
The `ann_l0_ref` / `ann_l1_ref` / `ann_l4_ref` / `ann_l5_ref` hierarchy is **empty, 0
categories**, exactly as liver's `L3_annot` was. Only the summary column survived.

| | cells | of total |
|---|---|---|
| T, 11 labels | 1,063,630 | 28.07% |
| **B cells** | **116,241** | **3.07%** |
| plasma cells | 45,422 | 1.20% |
| ILC3 | 4,317 | 0.11% |
| **lymphoid** | **1,229,610** | **32.45%** |
| unassigned (code -1) | 180 | |

**CTCL is the most lymphoid-rich tissue in the corpus**, above lung's 29.4%, and its B-to-T
ratio (15.2%) sits beside ccRCC's (12.6%) rather than lung's (86.3%).

### It joins at the cell level, which nothing else does

`cell_id` is Xenium format (`aaaaabnf-1`) and `sample_id` uses our own section naming
(`AX10-SKI-0-FFPE-1-S7`), with exactly 78 levels. So the key is the **pair**
`(sample_id, cell_id)`: 3,787,174 distinct `cell_id` values across 3,789,030 rows means 1,856
ids repeat between sections. This is the only annotation we hold that can be joined cell to
cell, and it is what CellTypist still cannot do.

### It is both cohort and control

MF lesions are lymphoid-dense, and now known to contain B cells, but a T-cell lymphoma
infiltrate is not the same thing as an organised follicle. So CTCL can answer a question no
other tissue can: **are these B cells organised, or merely present?** If the detector scores
MF like it scores real aggregates while the B cells turn out scattered, the detector is
measuring lymphoid density rather than lymphoid organisation, which is D27's concern made
testable for the first time.

### One contradiction to settle

Skin and CTCL are the same tissue annotated against the same reference atlas, and they
disagree by three orders of magnitude: **80 B cells in skin's 910,640, against 116,241 here**.
Either MF lesions genuinely recruit B cells that normal and inflamed skin lack, which is
plausible and interesting, or skin's B call is broken. **D30 used skin's 80 to rule skin out**,
so that number now needs re-checking before it keeps carrying that weight.
