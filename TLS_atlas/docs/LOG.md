# Working log

Newest first. One entry per working session or Monday review. Keep it short: what moved,
what is blocked, what is being asked of whom. This is the file to read after a week away.

---

## WHERE THINGS STAND — read this first (updated 2026-08-17)

**D2 IS ANSWERED.** "Joint" = use BOTH the H&E image embedding and the expression embedding,
concatenated (512 + 512 = 1024). No learned fusion, nothing to recompute, no GPU campaign.
This unblocks Phase A, and it makes the V6 baselines natural: image-only vs ST-only vs both.
Code updated in `q1_separability.py` and `tile_level_analysis.ipynb`. Note the assembled
`*_tiles.h5ad` / `*_pooled.h5ad` files are ST-only, so joint work reads from the bank directly.

---

## Earlier snapshot (2026-08-14)

**The data.** 346 sections, 14 organs, Xenium (cells + positions + ~5,000 genes) plus matched
H&E. SIGMMA has embedded every 128 um tile as a 512-number fingerprint, all organs in one
shared space. Expert cell annotations exist for **2 of 14** organs — skin (Lloyd Steele,
910,640 cells, AD/Pso) and ccRCC (Danyial + Carlo, 3,092,679 cells, three treatment cohorts) —
plus two scRNA references. The other 12 are being chased.

**What the repo did before this project.** A five-stage patch-level pipeline: list sections →
build two missing embedding banks → detect TLS per section from a lymphoid gene signature →
classify maturity from H&E with YOLO → attach SIGMMA embeddings. Output: 3,432 "TLS" across 346
sections. It never touches individual cells and never asks who a TLS's neighbours are. Those
two gaps are this project.

**What this project is, after two reframes today.**
1. Carlo: TLS is a strict term and most of these tissues cannot have them. Primary object =
   **lymphoid aggregate**; TLS = the organised subtype. (D4)
2. Shadi: MintFlow and Steele et al. defined these structures *without* SIGMMA, so they are
   **ground truth for validating the SIGMMA space**, then extending it. (D12)

> **Phase A — validate.** Does SIGMMA recover expert-defined structures? skin + ccRCC, on disk.
> **Phase B — extend.** Cross-organ retrieval; liver and lung; what coordinates aggregation.

**Exactly where we are.** First step of Phase A. `check_join.py` returned **GO for ccRCC**
(98.2% cell_id overlap), so labelled cells can be mapped to bank tiles with no registration.
`q1_separability.py` is written and ready: can SIGMMA tell an aggregate tile from an ordinary
one? **If Q1 fails, nothing downstream matters** — which is why it runs first.

**The two blockers.** D2 (which representation is the joint embedding — one message to dj16)
and the skin section-ID join (suffix mismatch suspected, not a real failure).

---


## 2026-08-14 (evening) — Carlo's data inspected, papers read, Phase A started

Carlo gave seven paths (skin via Lloyd Steele, ccRCC via Danyial, his own T/TAM objects, two
scRNA references) and later the three papers. Measured contents in
[DATA_SUMMARY.md](DATA_SUMMARY.md). What changed:

- **D7 DECIDED** — skin and ccRCC share the *same* Xenium 5K panel, 5,000 genes intersecting.
  No cross-organ gene problem. Joint clustering viable.
- **WP6 control confirmed** — CXCL13, CCL19, CXCL12 on panel; CCL21 and LTB absent (note in
  methods; CCL19 covers the T-zone signal).
- **D4 grading is measurable in situ** — LAMP3, CR2, FCER2, BCL6, AICDA all on panel, so
  Fridman's maturity scheme can be called from expression.
- **D11** — adopt MintFlow's validated 10-gene TLS module (CXCL13, CCR7, LTA, CXCR5, CD8A,
  CD4, CCL19, CD79A, MS4A1, CD3E) rather than inventing one.
- **D12 reframed by Shadi** — the published work is *ground truth for validating SIGMMA*, not
  competition. Phase A / Phase B follows.
- **D14, D15** — validation design (V1–V6 with baselines) and what to measure in the embedding
  (Q1 separability → Q2 cross-organ → Q3 border niche), plus the harmony trap.
- **Skin has 80 B cells** in 910,640 — Carlo's biology confirmed at cell level. Skin is a
  TLS-negative control; Steele et al.'s **Tzone-like** niche with CCL19+CXCL12+ FRC-like
  fibroblasts is the T-zone arm without the follicle arm.
- **check_join.py: GO for ccRCC** — 98.2% cell_id overlap. Skin result still to read.
- `q1_separability.py` written, not yet run.

---

## 2026-08-14 (later) — first real numbers

Measured `tls_pooled_umap_all.h5ad`: **3,432 TLS across 346 sections, 14 tissues.**

Three findings, all logged in [DECISIONS.md](DECISIONS.md):

- **D1 effectively settled by data.** Cancer-only keeps 997 TLS / 134 sections; the six
  non-malignant tissues hold 2,435 TLS / 212 sections — 71% of the corpus. Liver + lung alone
  outweigh every cancer tissue combined. Also explains the corpus mismatch: the 184-row
  cancer-only corpus matches the `[1-184]` arrays, and the extra 212 sections are outputs from
  an earlier pre-restriction corpus.
- **D10 confirmed.** `disease` is identical to `tissue` in all 14 rows. There is currently no
  disease axis at all.
- **D4 — the detector is a within-section *relative* threshold.** `whole_embryo` has 14 "TLS"
  across 10 sections, which is impossible: TLS are ectopic structures of chronic inflammation.
  So cross-organ TLS density is not currently comparable, and whole_embryo becomes a free
  calibration control for the WP4 caller.

**Also learned (cluster):** farm22 is the right home for this project; the inherited
jobscripts request GPUs that `detect_tls_section.py` and `assemble_tls_anndata.py` never use.
Set `LSB_DEFAULT_USERGROUP` from `bugroup`, and build an own conda env rather than depending
on zh4's NFS venv.

---

## 2026-08-14 — project set up

**Moved**

- Read the existing `TLS_atlas/` pipeline end to end (stages 1–5 + the UMAP notebook).
  It delivers TLS detection, E/P/S subtyping and ST-macro pooled embeddings at tile
  level. There is no cell-level annotation and no kNN neighbourhood analysis yet —
  those are the new work.
- Wrote [PROJECT_PLAN.md](PROJECT_PLAN.md) (WP0–WP7), [DECISIONS.md](DECISIONS.md)
  (D1–D7), [DATA_INVENTORY.tsv](DATA_INVENTORY.tsv), [DATA_REQUESTS.md](DATA_REQUESTS.md).

**Blocked**

- WP0/WP1/WP2/WP3 blocked on external annotations — nothing requested yet.
- WP5/WP6 blocked on **D2** (what "the joint SIGMMA embedding" actually is). One
  question to dj16 unblocks the paper's central figure — ask this first.

- Sent the skin request to **Carlo** (who proposed the project). Awaiting reply.
- Wrote `audit_corpus.py` — answers D2 (partially), D7, D8 and the Figure 1 numbers from
  files already on disk, with no collaborator input needed.

**Next — none of these need the annotations**

1. Send dj16 the D2 + D8 message. Highest leverage; unblocks the central figure.
2. Run `python audit_corpus.py --all-tissues --out audit_report.md` on the farm and paste
   the numbers into D2/D7/D8. The panel-intersection result decides whether WP2 is even
   possible as designed.
3. Read PMID 37699391 and 34990248 → write the D4 grading criteria.
4. Build the WP5 kNN + section-shuffled null on the existing pooled embeddings. The
   machinery is input-agnostic; composition-based aggregate calls swap in later.
5. Take D1 and D4 to Carlo as a 15-minute conversation once they reply.
6. Send the remaining four requests (Yinshui ×2, Jonas, Marta, Adam).

**Asked of whom**

| Who | What | Sent | Chase after |
|---|---|---|---|
| Carlo | skin annotations (path / how annotated / QC) | 2026-08-14 | 2026-08-21 |
| dj16 | which representation is the joint embedding + its h5 key (D2); hest platform (D8) | — | — |
| Yinshui | GBM + CTCL annotations; who owns pediatric_ovary / whole_embryo | — | — |
| Jonas | liver annotations | — | — |
| Marta | pancreas annotations | — | — |
| Adam | RCC annotations | — | — |

---

# 2026-09-14

## 15:35 — Meeting with Mo and Dabin: what they asked for

**Recorded from Shadi's account of the meeting, not from a transcript.** Where Dabin's
suggestion is only half-remembered it is marked as such rather than guessed at.

**Asked for, in order:**

1. **Check whether the crop tiles come up in the first ranks.** Partly answered already —
   `tls_top_hits.py --reference annotated` ranks every tile of the other annotated slides and
   reports precision@k plus the rank of each other patient's first crop tile. Every one of the
   6 queries puts another patient's confirmed TLS tile in the top 16; 4 of 6 in the top 5.
2. **A spatial figure: the query image, then 6 images, with the tiles that appear in the
   top N marked on them.** Dabin's version used **N = 50**. Carlo added: draw the TLS
   annotation (red) and overlay where the retrieval lands. NOT YET BUILT.
3. **A comparison against UNI** — Mo. **Dabin disagreed**: it should be against a model
   trained on *both* image and gene expression, not an image-only model. She named something
   specific; **the name was not captured and must be asked again.** This matters — it changes
   what the baseline is and therefore what the claim can be.
4. **A second figure: tiles in the ranking that come from OTHER cohorts, showing whether they
   are similar molecularly or TLS-wise.** NOT YET BUILT.
5. **Explore the retrieved tiles molecularly.** Needs Carlo.

**Where the analysis already stands, relevant to the above**

- Tile level, reference = other annotated slides (every tile labelled), label = inside
  Carlo's crop. `notebooks/tls_retrieval_house.ipynb` section 9, job 249318:

  | query | P@10 | P@100 | lift@100 | best other-patient rank |
  |---|---|---|---|---|
  | crop | 0.27 | 0.32 | 1.9x | 3-16 |
  | detector | **0.53** | **0.47** | **2.8x** | 1-6 |

  Detector queries beat crop queries on every tile-level measure. Base rate 0.15-0.19.
- Slide level, all 449 corpus slides (`crop_ranks.py`): the 30 ordered pairs of Carlo's
  6 slides have median rank **26 of 449**, 27 of 30 inside the top 50. CV7<->CV9 is #3/#2 and
  CV1-FO-1<->CV5 is #3/#2, both reciprocal.
- **Concentration caveat, from section 9:** `top100_dominant_share` is 0.89-1.00 for four of
  the six crop queries. The top 100 is usually ONE slide. So precision@100 is substantially
  "found the right slide", not "found the right tiles across patients". Any figure built for
  request 2 should show this rather than hide it.
- **The crop label is sparse, and that biases every precision number downward.**
  `CV7-KID-0-FT-1-s3` has 73 detector calls and NO crop; CV7-FO-1 has 147 and CV7-FT-3-S3 has
  107, all unannotated. Carlo boxed one clear example per patient, not every TLS. So tiles
  outside a crop are UNKNOWN, not negative, and the reported precision is a floor.

**Next**

1. Build the spatial figure (request 2): query slide + 6 panels, crop outline in red,
   top-50 retrieved tiles overlaid. `run9_detector_only.ipynb` Figure 11 already draws a
   section with crops and detector calls — extend that rather than start again.
2. **Ask Dabin for the name of the image+GE baseline model** she proposed instead of UNI.
   Blocking for request 3.
3. Ask Carlo (a) exact crop outlines -- `docs/TLS_CROPS.tsv` is still `provisional=1` and now
   feeds the query, the label and three separate numbers; (b) whether the top unannotated hits
   (CV3-KID-0-FT-2-s3, CV8-KID-0-FT-1-s3, CV7-KID-0-FT-1-s3) are TLS.
4. Cross-cohort figure (request 4) on top of `tls_cohort_bars.py`, which already ranks all
   450 slides across 14 cohorts.

**Commands / provenance**

```bash
bsub < top_hits.sh        # tile level, both reference definitions
bsub < top_hits_det.sh    # detector queries
bsub < nb_house.sh        # the notebook, sections 1-9   (job 249318, 0 errors, 6 figures)
python crop_ranks.py      # slide-level rank of Carlo's 6 among all 449
```

---

# 2026-09-16

## 13:58 — Meeting with Carlo: retrieve with cell-type rules, then check what comes back

**From Shadi's account, not a transcript.** Four short points; the interpretation below is
mine and the ambiguity in point 1 is flagged rather than resolved.

**Asked for**

1. **Focus on the interesting one.** >>> AMBIGUOUS, ASK HIM. <<< Could be the interesting
   *slide* (CV1-FT-2, the only crop that concentrates his named states — IFN+ 3.6x, LAG3+
   3.4x), the interesting *hits* (CV3-FT-2-s3 / CV8-FT-1-s3 / CV7-FT-1-s3 keep ranking top and
   have no crop), or the interesting *state* (the crops actually concentrate ZNF683+ 2.14x and
   CD4+ LGMN+ Treg 2.09x, both above LAG3+ 1.66x and IFN+ 1.37x). Different work follows from
   each.
2. **Use different cell types and categories to retrieve better** — the query becomes a
   cell-type rule instead of the crop box or the detector. `ccrcc_cell_states.parquet` has
   `terminal_label` (28 types) and `annotation_merged` (16 states), so one query set per rule.
   This is Run 3's `tls_retrieval_rule.py` machinery pointed at a wider label set.
3. **Some measurement** — no new metric needed. recall@k% (chance = k% exactly, so it is the
   one that travels across reference scopes), MRR with its chance level, precision@k, lift@k,
   and the per-patient first-hit rank. All already in `tls_tile_retrieval.py`.
4. **Check the cell-type distribution of the retrieved tiles** — the new piece. For the tiles
   a rule retrieves, compute composition vs background. This closes the loop: if a rule
   retrieves well but the returned tiles do not look like the query compositionally, the
   retrieval is keying on something other than cell content.

**Next**

1. One question to Carlo to resolve point 1. Send it with the three other outstanding
   questions (below) rather than separately.
2. Per-rule query sets over both label columns, measured with the existing metric set. One
   table: rule x metric.
3. Composition of the retrieved tiles vs background for the best few rules, with a figure.

**Questions identified and NOT yet sent — worth sending together**

| Who | What | Since |
|---|---|---|
| Dabin | the name of the image+GE baseline she proposed instead of UNI — **blocking the baseline comparison** | 2026-09-14 |
| Carlo | exact crop outlines; `TLS_CROPS.tsv` is still `provisional=1` and defines query AND label | ongoing |
| Carlo / h5ad owner | which slice does the CV9 H&E correspond to? 57% of CV9's cells in the h5ad fall outside its own image (two stacked slices) | 2026-09-15 |
| Carlo | are the top unannotated hits TLS? CV3-FT-2-s3, CV8-FT-1-s3, CV7-FT-1-s3 | 2026-09-14 |

**Shipped since the last entry**

- `docs/CROP_MARKERS.html` — all 6 slides, TLS-associated cells vs each crop, per-state
  enrichment, suggested boxes in microns. Run 13 / Figure 15 in `RETRIEVAL.md`.
- `docs/SPATIAL_RETRIEVAL.html` — 36 spatial figures (3 scales x 6 queries x 5%/10%), plus
  `docs/SPATIAL_RETRIEVAL_unfiltered.html` for comparison. Answers Mo's 2026-09-14 ask.
- Dabin's low-cell-tile filter adopted (`MIN_CELLS=10`, her code in the notebook, counts
  cross-checked 100% against `tile_cell_counts.py`). Measured effect on our image-only
  numbers: **none** to three decimals at every scope.
- `notebooks/tls_figures.ipynb` — one notebook generating all three figure families by calling
  `tls_call_check.build()`, `crop_markers.build()` and `tls_spatial_fig.figure()`. The spatial
  figure moved out of the notebook into `tls_spatial_fig.py` so there is one implementation.
- **CV9 frame mismatch found** by an assertion that existed for exactly this: its cells span
  two stacked slices. Included with in-frame cells only plus a diagnostic panel, never clipped.

**Commands**

```bash
bsub < crop_markers.sh      # 6 figures + 3 csvs   (job 454409, 37 s, 646 MB)
bsub < nb_figures.sh        # the combined notebook (job 456079, 19 figures, 1,598 MB)
python crop_markers_report.py     # docs/CROP_MARKERS.html
python spatial_report.py          # docs/SPATIAL_RETRIEVAL.html
```
