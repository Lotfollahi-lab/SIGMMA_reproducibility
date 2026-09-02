# Status — updated 2026-09-02

## Where I am
Corpus settled at **450 sections, 14 tissues, 76.3M cells**, all paths resolvable (D29).
The constraint is annotation, and the per-tissue state is now measured and frozen in
[DATA_SUMMARY.md](../docs/DATA_SUMMARY.md), with ownership in
[DATA_INVENTORY.tsv](../docs/DATA_INVENTORY.tsv).

**Only ccRCC and lung have a usable B compartment** (D30), and a lymphoid aggregate needs one.
Lung leads by an order of magnitude: 1.55M B, 2.31M plasma, 29.4% lymphoid. ccRCC has 24,542 B
and the by-eye TLS confirmation. skin has 80 B cells in 910,640. adrenocortical, glioblastoma
and now liver do not resolve B cells at all.

**Liver is closed as a question and disappointing as an answer.** `L3_annot` and `L2_annot`
are single-category 'Low quality' over all 1,809,727 cells, confirmed through anndata rather
than our own reader, and the single-entry colour palette says the labels were never written.
`L1_annot` is usable but coarse: Immune 462,046 vs nothing else. `leiden_L3` keeps 66 clusters,
so a 66-row mapping from Zichen would recover it.

## Next step
Read `logs/probe.830524.out`. It decides whether CellTypist cells can be joined to our
sections at all, and everything about automated-versus-manual agreement waits on it.

## Open questions
- **Can the CellTypist labels be decoded and joined?** `celltypist_label` holds digit strings
  whose vocabulary is not in the file; the ids are a foreign namespace. Both must be solved
  before agreement can be measured.
- **Is the cross-organ framing supportable on two tissues?** Liver did not become the third.
  Worth raising with Mo and Carlo before more analysis assumes breadth.
- **Where is PBC 11b?** Zichen's flagged candidate TLS section, not yet located in the object.
- **D1 is cheap now** — the 14-tissue index exists; nothing switches until `TLS_CORPUS` is set.

## Blocked on
- **Zichen** — the 66-row `leiden_L3` cluster-to-label map. Highest value request open.
- **Ciro (cs59)** — read access to the CTCL zarr under `/nfs/team298/cs59`.
- **Duy Pham** — the raw lung folder; the annotation itself already reads.
- **am74** — CellTypist model order and an id mapping.
- **dj17** — ccRCC patient IDs, the last thing before decision B.

## Housekeeping
- Check size and checksum before counting a fresh download. Both adrenocortical counts came
  from truncated files.
- `corpus_sections_all.csv` has 451 rows for 450 sections; one pancreas section duplicated by
  the manifest merge. `load_corpus()` warns.
- Untracked and unexplained in the tree: `annotation_confidence.{py,sh}`, `celltype_map.py`,
  `docs/CELLTYPE_MAP.tsv`, `docs/q1_auroc_table.{html,pdf}`, `../state_of_data.pdf`.
- `notes/meetings/2026-08-21-sigmma-group.md` still uncommitted; it carries names.
