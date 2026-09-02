# Status — updated 2026-09-01

## Where I am
The corpus question is settled and the annotation question is now the constraint.
**450 sections, 14 tissues, 76.3M cells**, all with resolvable paths (D29) — up from 184
sections and 8 tissues, after removing one filter in `build_corpus_sections.py`.

Of five manual annotations in hand, **only ccRCC and lung have a usable B compartment** (D30).
Lung is the strongest by an order of magnitude: 1.55M B cells, 2.31M plasma, 29.4% lymphoid.
skin has 80 B cells in 910,640. adrenocortical and glioblastoma do not resolve B cells at all.

Liver is the deciding tissue: 40 full-panel sections, 10.1M cells, the only `patient_id` in the
corpus, and the disease context where aggregates are documented — but its `L2_annot`/`L3_annot`
read as "Low quality" throughout, so its B compartment is unmeasured.

## Next step
Run `liver_scores_to_labels.py`. Liver joining ccRCC and lung is the difference between a
three-tissue cross-organ claim and a lung-versus-kidney comparison, which is a different paper.

## Open questions
- **Does liver have a B compartment?** The score columns answer it without waiting for Zichen.
  `PBC 11b` is his flagged candidate section for a TLS.
- **Was "L2/L3 all Low quality" my bug?** The same categorical reader mis-decoded the
  CellTypist labels. Re-check through anndata.
- **Can the CellTypist labels be decoded and joined?** `celltypist_label` holds digit strings
  whose vocabulary is not in the file; ids are a foreign namespace. Both must be solved before
  manual-versus-automated agreement can be measured at all.
- **Is the cross-organ framing still supportable?** Two confirmed tissues, one pending. Worth
  raising with Mo and Carlo before more analysis assumes breadth.
- **D1 is now cheap to answer** — the 14-tissue index exists; nothing switches over until
  `TLS_CORPUS` is set.

## Blocked on
- **Zichen** — a liver annotation with labels, or how the score columns were computed.
- **Ciro (cs59)** — read access to the CTCL zarr under `/nfs/team298/cs59`.
- **Duy Pham** — the raw lung folder (`/nfs/t348_imaging/Mo_Josie_collab`); the annotation
  itself is already readable.
- **am74** — the CellTypist model order and an id mapping.
- **dj17** — ccRCC patient IDs, still the only thing standing between us and decision B.

## Housekeeping
- Both adrenocortical counts came from partial downloads. Check size and checksum before
  counting anything from a fresh file.
- `corpus_sections_all.csv` has 451 rows for 450 sections; one pancreas section is duplicated
  by the manifest merge. `load_corpus()` warns.
- `logs/` holds ~150 files from a fortnight of runs; worth a clear-out.
