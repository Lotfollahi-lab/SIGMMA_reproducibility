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
| CTCL | 78 | 2,926,601 | — | — | — | — | zarr, permission denied |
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

The two corpora **overlap partially in both directions**. Until there is a cell-level join,
the honest statement is 'an annotation exists for this tissue', not a percentage.

## What can be said now

| | |
|---|---|
| annotation in hand and usable | ccRCC, lung |
| annotation in hand, no B compartment | skin (80 B cells in 910,640) |
| annotation in hand, B unresolved | adrenocortical (single `Lymphoid` class), glioblastoma (tumour-state labels), liver (`L1_annot` Immune only) |
| blocked on permissions | CTCL (zarr under /nfs/team298/cs59) |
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
