# The match-slice question — which slide is which

**Open. Nothing here is blocking the CTCL analysis; it decides how many sections the other
three tissues contribute.** Raised 2026-09-04. Drafted messages are in
[DATA_REQUESTS.md](DATA_REQUESTS.md); the naming rules the code applies are D35 and its
addendum in [DECISIONS.md](DECISIONS.md); the untested part is A4 in
[ASSUMPTIONS.md](ASSUMPTIONS.md).

---

## Why there are two names for one slide

Every slide passes through two files, written by two people at two stages.

**The embedding bank** —
`/nfs/team361/dj16/projects/SIGMMA/outputs/cross_tissue_retrieval/sigmma_dense_attnpool_gex_svg_a01/36852/embeddings_step2000_allsplit/<tissue>.h5`,
symlinked as `/lustre/scratch126/cellgen/lotfollahi/zh4/SIGMMA/TLS/bank/<tissue>.h5`. Its
`section_id` values are long and precise: `TB16-0266_RML_O-S6` = donor, lobe, tissue block,
slice. They look like the Xenium output folder names. Owner: **dj16**.

**The annotation** — a different file per tissue, written by whoever labelled the cells, from
their own sample sheet. Owner: a different person each time.

No convention was agreed between them, so the same slide carries two names. The labels cannot
reach the tiles until the two are matched, and a wrong match puts one slide's labels onto
another slide.

## What that costs when it goes wrong

`bank/lung.h5` has `TB16_0266_RLL_Q-S6`. A name in dp26's CSV matched it, and only **170 of
695,769 cells** actually lined up — the labels belonged to a different slide. Those 170 were
coincidental cell-id collisions, so the failure produced *wrong* cells rather than none.

`cell_tile_join.py --min-labelled-frac` (default 0.02) now discards any section whose matched
cells fall below 2% of its cells. Genuine sections sit near 100%, spurious ones three orders of
magnitude lower, so the floor separates them cleanly. That guard is why lung fell from 6
sections to 4 — a correction, not a loss.

---

## Case 1 · LUNG — the annotation name is shorter · **the highest-value question**

| file | field | example |
|---|---|---|
| `bank/lung.h5` | `section_id` | `TB16-0266_RML_O-S6` |
| `dp26/Xenium_Lung_PA/cellassign_result/cellassign_full_result_xenium_merged_Oct_parsed_filtered_29Nov25.csv` | `sample_id` | `TB16-0266_RML` |

`sample_id` reads like `section_id` with the block letter and the slice number removed. If one
lobe yielded several slices, `TB16-0266_RML` does not say which slice was labelled.

**Ask dp26 (cc Amir): does `sample_id` identify the lobe/block, or one specific slice?**

- lobe → the labels can be attributed to whichever slice `lung.h5` holds for that block, and
  lung goes from **4 usable sections to 14**
- slice → 22 `sample_id` values have no counterpart in `lung.h5`, and those runs are worth
  requesting

Not automatable, and this is why: the 28 `sample_id` values are inconsistent with each other.
Some carry a block letter (`TB17_0361_LUL_N`, `TB16_0266_LLL_K`), some do not
(`TB16-1337_LLL`).

**Already ruled out, do not re-check:** `dj16/data/sanger_in_house_xenium/sanger_MANIFEST.csv`
holds no crosswalk. Its 16 lung rows use the bank's long form and its `annotation` column is
NaN for every one.

The ten unmatched `section_id` values and their nearest `sample_id`:

| `bank/lung.h5` | nearest in dp26's CSV |
|---|---|
| `TB16-0266_RML_O-S6` | `TB16-0266_RML` |
| `TB16-1337_LLL_C-S5` | `TB16-1337_LLL` |
| `TB16-1337_RML_G-S5` | `TB16-1337_RML` |
| `TB17-0628_RMI_C-S7` | `TB17-0628_RMI` |
| `TB17_0361_LLL_P-s5` | `TB17_0361_LLL` |
| `TB17_0361_RLL_C-S5` | `TB17_0361_RLL` |
| `TB18_0499_RLL_E1-S4` | `TB18_0499_RLL` |
| `TB18_0499_RML_D1-S4` | `TB18_0499_RML` |
| `TB21_0089_LUL_A1-S4` | `TB21_0089_LUL` |
| `TB21_0089_RML_D1-S4` | `TB21_0089_RML` |

## Case 2 · SKIN — the annotation name merges two slides

| file | field | example |
|---|---|---|
| `bank/skin.h5` | `section_id` | `BK24-SKI-28-FO-1-s3` **and** `BK24-SKI-28-FO-2-s3` |
| `mm58/gplearner_reproducibility/05_gpfinder/skin/data/adata_xenium.h5ad` | obs `xenium_id` | `BK24-SKI-28-FO-1-2-S3` (one value) |

Two forms of merge:

| `bank/skin.h5` (two entries) | `adata_xenium.h5ad` (one) | reading |
|---|---|---|
| `BK24-SKI-28-FO-1-s3` + `BK24-SKI-28-FO-2-s3` | `BK24-SKI-28-FO-1-2-S3` | two FO numbers, one slice |
| `BK25-SKI-27-FO-2-s3` + `BK25-SKI-27-FO-4-s3` | `BK25-SKI-27-FO-2-4-S3` | two FO numbers, one slice |
| `BK30-SKI-28-FO-1-s3` + `BK30-SKI-28-FO-1-s4` | `BK30-SKI-28-FO-1-S3-4` | one FO, two slices |
| `BK39-SKI-27-FO-2-s3` + `BK39-SKI-27-FO-2-s4` | `BK39-SKI-27-FO-2-S3-4` | one FO, two slices |

Almost certainly two pieces of tissue on one slide, labelled together. `--merged-ok` exists for
exactly this case but only splits on `_`, so it never matched these. **Decoding them is worth
about 8 sections**, with the standing caveat that the two share one annotation and cannot be
separated again afterwards.

**Ask Lloyd Steele (via Carlo):** does `FO-1-2-S3` mean FO-1 and FO-2 were annotated together
on one slide? And is `mm58`'s copy current, or should the object come from you directly — it
sits inside someone else's project so its age is not readable.

The remaining ~25 unmatched are a genuine extra serial series nobody annotated:
`BK25-SKI-27-FO-5-S7-A1` through `-S51-D2`.

## Case 3 · CTCL — only the capital letter differs · **already solved in code**

| file | field | example |
|---|---|---|
| `bank/CTCL.h5` | `section_id` | `AX10-SKI-0-FFPE-1-s7` |
| `ss69/mf_xe_v2_20260825_3d675be33d.h5ad` | obs `sample_id` | `AX10-SKI-0-FFPE-1-S7` |

Same slide, different capitalisation. `match_sections` folds case when no two annotation names
collide once lowercased — 0 collisions here — which took the join from 27 sections to **58**.

Nothing to ask about the names. What remains is coverage: 20 `sample_id` values have no entry
in `CTCL.h5` (all `DG*`), and 20 `CTCL.h5` sections have no `sample_id` (all `AX*` plus
`P677A`).

`-sNN` is **not** interchangeable here, and this file proves it: `mf_xe_v2_...h5ad` contains
both `DG33-SKI-0-FFPE-1-s3` and `-s4`, and both `DG36 -s2` and `-s3`. The annotation itself
distinguishes slices.

## Case 4 · ccRCC — the names agree; the slide sets differ

| file | field |
|---|---|
| `bank/renal_cell_carcinoma.h5` | `section_id` — 54 sections, donors CV1–CV9 |
| `cl35/Mintflow/adata_st.h5ad` | obs `batch_renamed` — 50 values |

Spelling agrees; 33 match. No naming question at all. Two separate facts:

- 11 `batch_renamed` values are **`DI`** donors — DI10, DI12, DI13 — and no `DI` donor appears
  anywhere in the bank. **Ask Danyial (via cl35) whether those runs can be ingested**: worth
  33 → 44 sections.
- 21 `section_id` values have no `batch_renamed` entry, and these are **settled, not a
  question**: they are extra serial slices from blocks that were annotated. `CV1-KID-0-FT-1`
  holds 62,947 cells against `CV1-KID-0-FT-1-s5`'s 87,470, with different coordinates and
  separate `spatial_data_processed.h5` files, so they are genuinely different slices.
  Trimming `-sNN` to force a match would attach one annotation to two different slices and
  double-count it. Trimming also scores worse: exact 33, case-folded 33, trimmed 32, with 8
  colliding groups.

## Case 5 · dj16 — where the long names come from

The bank made the long form, so dj16 is the only person who can say whether a shorter alias
exists anywhere.

**Ask dj16:** where do `section_id` values in
`embeddings_step2000_allsplit/{lung,skin}.h5` originate, and is a short alias recorded? If they
come straight off the Xenium output folder names, that closes it and the question goes back to
dp26.

---

## Scoreboard

| tissue | sections joined | of | what an answer would give |
|---|---|---|---|
| CTCL | 58 | 78 | +20 if cs59 can share the `DG*` runs |
| ccRCC | 33 | 54 | +11 if the `DI` runs can be ingested |
| skin | 18 | 84 | +8 from decoding the merged names |
| **lung** | **4** | **16** | **+10 from one line by dp26** |

Lung is the worst affected and the cheapest to fix.
