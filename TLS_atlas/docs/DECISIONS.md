# Decision log

One entry per decision that would change results if reversed. Append, never rewrite —
if a decision changes, add a new entry that supersedes the old one and say why. Anything
a reviewer could ask "why did you do it that way?" belongs here.

Format: `## Dn — title` · **Status** (open / decided / superseded) · **Decided on** ·
**Blocks** · **Options** · **Choice + rationale**.

---

## D1 — Tissue scope: cancer-only or all 14?

**Status:** open · **Blocks:** WP0 (who to ask), and every downstream count.

`tls_common.cancer_tissues` restricts the corpus to 8 malignant tissues (CTCL, ACC, GBM,
RCC, hest_IDC/LUAD/PAAD/SKCM). The bank and the `anndata/` outputs span 14 (adding liver,
lung, pancreas, pediatric_ovary, skin, whole_embryo).

- **Option A — 8 cancer tissues.** Cleaner story, matches the existing corpus builder,
  fewer annotations to chase.
- **Option B — all 14.** The non-malignant tissues are what make "conserved across
  disease contexts" a real claim rather than a pan-cancer claim; whole_embryo is a
  developmental control for lymphoid organogenesis.

**Recommendation: B — and the measured corpus makes it the only defensible option.**
From `tls_pooled_umap_all.h5ad` (2026-08-14): 3,432 TLS across 346 sections, 14 tissues.

| | TLS | sections |
|---|---|---|
| 8 cancer tissues | 997 (29%) | 134 |
| 6 non-malignant (liver, lung, pancreas, pediatric_ovary, skin, whole_embryo) | 2,435 (71%) | 212 |

Cancer-only discards 71% of the TLS and 61% of the sections; liver + lung alone (1,748)
outweigh every cancer tissue combined.

Per tissue: lung 928/16 · liver 820/37 · CTCL 375/60 · pediatric_ovary 340/48 ·
renal_cell_carcinoma 243/43 · pancreas 200/41 · hest_IDC 180/4 · skin 133/60 ·
glioblastoma 96/14 · hest_LUAD 46/2 · adrenocortical_carcinoma 28/6 · hest_PAAD 19/3 ·
whole_embryo 14/10 · hest_SKCM 10/2.

This also explains the corpus mismatch exactly: `corpus_sections.csv` holds 184 rows
(cancer-only), of which 134 yielded >=1 TLS — matching the `[1-184]` array range. The other
212 sections are outputs from an earlier, pre-restriction corpus. Adopting B therefore means
rebuilding the corpus to ~350+ rows **once, deliberately**, after which every `--idx`
renumbers and the arrays must re-run over the full new range.

Note the thin tissues: the four hest cohorts have 2–4 sections each, and ACC 6. Per-tissue
statistics there are unreliable; they can support the cross-organ claim but cannot carry it.

**Decided:** _pending_ — awaiting Carlo, but the data argues for B.

---

## D2 — What exactly is "the joint SIGMMA embedding"?

**Status:** open · **Blocks:** WP5, WP6 — the central figure. Nothing here is meaningful
until this is pinned.

The bank stores `image_emb_{scale}` and `st_emb_{scale}` as separate datasets, and
`assemble_tls_anndata.py` / the existing notebook use `st_emb_macro` only. "Joint" could
mean: (a) concatenation of the two, (b) the model's fused/attn-pooled representation, (c)
the contrastive-aligned space in which image and ST embeddings are comparable.

**Action:** ask dj16 (bank author) which representation the SIGMMA paper calls joint, and
whether the bank stores it or it must be recomputed from the checkpoint. Record the answer
here with the exact h5 key.

**Decided:** _pending_

---

## D3 — Cell-label vocabulary

**Status:** decided (provisional) · **Blocks:** WP1, WP2.

Three levels, fixed: `level1` lineage → `level2` subset → `level3` state. Anchor terms to
Cell Ontology where one exists. External labels map in via a reviewed
`label_crosswalk.tsv`, never via ad-hoc string matching in a notebook.

**Rationale:** five collaborators will send five ontologies at five granularities. The
crosswalk being a data file means the mapping is reviewable and diffable.

---

## D4 — Aggregate vs TLS-like vs mature TLS

**Status:** open · **Blocks:** WP4.

Current detector is a lymphoid-signature score on a 32px grid → KMeans → connected
components ≥ ~100×100 µm, then YOLO E/P/S-TLS on the H&E crop. That defines "lymphoid-rich
region", not TLS maturity by composition.

**Confirmed empirically (2026-08-14): the detector is a *within-section relative*
threshold, not an absolute one.** It keeps the highest-scoring of 5 KMeans clusters per
section, so it returns "the most lymphoid-looking region in this section" regardless of
whether a TLS exists. The proof is `whole_embryo`: 14 "TLS" across 10 sections. An embryo
cannot have tertiary lymphoid structures — TLS are ectopic structures of chronic
inflammation; what is there is *developing* lymphoid tissue (thymus, spleen, node primordia).

Two consequences:
- **Cross-organ TLS density is not currently comparable.** Lung's 58 TLS/section vs skin's
  2.2 may be biology, or section size, cell density, or how the top cluster fragments into
  connected components. Keep that comparison out of any figure until WP4 re-calls by
  composition.
- **`whole_embryo` is a free calibration control.** If the WP4 composition-based caller still
  finds TLS there, the definition is too loose. Keep those 10 sections in for that purpose.

**Carlo's input (2026-08-14), which supersedes the framing above.** TLS has a strict
meaning and is typical of cancers — not of atopic dermatitis, psoriasis, developmental
tissue or whole embryo. The primary object of the paper should therefore be the **lymphoid
aggregate** — a clump of immune cells organising some biological function — with **TLS as a
graded subtype** at the organised end of that spectrum.

This is a strengthening, not a retreat. The corpus is 71% non-malignant, which under a TLS
framing was a liability; under an aggregate framing development, inflammation and cancer
become three contexts in which one programme is deployed, and the conserved-process claim
gets *stronger*. Rename throughout: primary object = lymphoid aggregate; `aggregates/`
outputs already use the right noun.

### Draft per-tissue expectation — to sanity-check with Carlo, and used to VALIDATE the caller, never to filter

| Tissue | Expect genuine TLS? | Notes |
|---|---|---|
| hest_IDC / LUAD / PAAD / SKCM | yes | TLS well documented in these cancers |
| renal_cell_carcinoma | yes | TLS well documented |
| adrenocortical_carcinoma | plausible | cancer, little TLS literature |
| liver (AIH/PBC/PSC) | plausible | portal lymphoid aggregates and germinal centres documented |
| lung | plausible | iBALT forms in chronic lung inflammation — genuine tertiary lymphoid tissue |
| glioblastoma | **doubtful** | CNS immune-privileged, GBM notoriously immune-cold. 96 detections / 14 sections is more likely the relative-threshold artefact than real organisation |
| CTCL | **confounded** | it is a **T cell lymphoma** — a lymphoid-signature detector finds the *tumour*, not immune organisation. 375 detections (2nd largest tissue). Malignant vs reactive T cells must be separated before any of it counts as an aggregate |
| skin (AD / Pso) | no — aggregates only | per Carlo; confirm the cohort's disease contexts |
| pancreas | aggregates only | unless an autoimmune/T1D context is present |
| pediatric_ovary | unlikely | developmental |
| whole_embryo | **no** | lymphoid *organogenesis* (thymus, spleen, node anlagen) is primary/secondary lymphoid tissue — definitionally not tertiary. Free calibration control |

**Recommendation:** define by composition once WP1 lands (B/T density, B-zone/T-zone
separation, GC markers), graded per PMID 37699391 / 34990248, keeping the signature+YOLO
call as an independent comparator. Report agreement between the two — disagreement is
itself informative and pre-empts the obvious reviewer question.

**Decided:** _pending_

---

## D5 — Unit of observation for co-occurrence

**Status:** decided (provisional) · **Blocks:** WP3.

Per aggregate, with section as covariate and **patient** as the grouping unit for
significance. Sections from the same patient are not independent; treating them as
independent inflates every co-occurrence p-value.

---

## D6 — Embedding scale for the neighbourhood analysis

**Status:** open · **Blocks:** WP5.

`macro` (scale_idx 2) is what the existing pipeline uses. It matches typical TLS size, but
that is inheritance, not justification.

**Recommendation:** stay at macro, and show the kNN result is stable at meso as a
supplementary check.

---

## D7 — Shared gene space across organs

**Status:** open · **Blocks:** WP2 (caps what a "state" can mean).

Xenium panels differ between tissues. If the intersection across the in-scope organs is
small, B/T *states* cannot be defined identically everywhere.

**Action before WP2:** compute the panel intersection per tissue pair and record the
numbers here. If the intersection is too small, the fallback is per-organ states mapped to
each other by marker overlap, rather than a single joint clustering — a materially
different WP2. Do not discover this after clustering.

---

## D8 — Are the `hest_*` tissues cell-resolved at all?

**Status:** open · **Blocks:** WP1 scope.

The Sanger in-house corpus is confirmed **Xenium** (imaging-based, one segmented cell per
row). The four `hest_*` tissues come from MahmoodLab's HEST compendium, which is largely
**spot-based** (Visium / legacy ST). If so, a "cell" in those sections is a 55 µm spot
containing 1–10 cells, and cell-level B/T annotation is not possible there in the same
sense — they can contribute patch-level evidence (WP5/WP6) but not cell states (WP1–WP3).

Also check: `build_corpus_sections.py` resolves paths against `sanger_MANIFEST.csv` only,
so `hest_*` rows may have empty `he_zarr`/`spatial_h5`. The script prints `unresolved_he`.

**Action:** verify the platform per hest tissue, and record which WPs each can enter.

**Decided:** _pending_

---

## D9 — Harmonising segmentation and cell-level QC across donated annotations

**Status:** open · **Blocks:** WP1, and every cross-organ count comparison.

Each collaborator segmented their own Xenium data and applied their own minimum
transcripts-per-cell. Both choices bias **lymphocytes specifically**: B and T cells are
small and RNA-poor, so they sit at the bottom of the count distribution and are removed
preferentially by any count filter. Segmentation method (10x default expansion vs
multimodal vs Baysor/proseg) changes cell number, cell size and counts per cell
systematically, and its errors concentrate inside dense lymphoid aggregates — exactly our
regions of interest. Transcript spillover between packed B and T cells can manufacture a
spurious "intermediate B/T state".

**Options:** (a) accept heterogeneous segmentation and model it as a covariate;
(b) re-segment everything uniformly from raw transcripts (expensive, and needs raw access);
(c) accept heterogeneity but harmonise the *count threshold* downward to the most permissive
common value and report per-tissue cell recovery.

**Recommendation:** (c) plus (a) — never compare raw lymphocyte densities across organs
without showing the per-tissue threshold and segmentation method alongside. Record both in
`DATA_INVENTORY.tsv` for every donated dataset.

**Decided:** _pending_

---

## D10 — The `disease` axis is currently just the tissue name

**Status:** open, and **confirmed empirically 2026-08-14** — a `groupby(['tissue','disease'])`
on the pooled object returns exactly 14 rows, one per tissue, with `disease` identical to
`tissue` in every one (liver included, since the notebook collapses its clinical subtypes).
The disease axis currently carries zero information beyond organ.
· **Blocks:** the "cross-disease-context" half of the paper's central claim.

`build_corpus_sections.py` populates `disease` only from the liver metadata and then does
`df["disease"] = df["disease"].fillna(df["tissue"])`. So for 13 of 14 tissues,
`disease == tissue`. Liver is the sole exception (AIH / PBC / PSC / RAIH / RPSC), and
`TLS_umap_analysis_all_tissues.ipynb` collapses even those back to `'liver'` for the harmony
batch key.

Consequence: the corpus currently has **one disease per organ**. Any claim of conservation
"across disease contexts" is, as the metadata stands, the same variable as "across organs"
under a second name — and harmony batch-correcting over `disease` is therefore correcting
over `tissue`, which is worth stating explicitly wherever that UMAP appears.

**Action:** ask each data owner whether real clinical/disease metadata exists for their
cohort (asked of Carlo 2026-08-14). If it does, ingest it as a genuine `disease` column and
keep `tissue` separate. If it does not, either scope the claim down to cross-organ
conservation, or lean on liver — the only tissue with an internal disease axis — as the
within-organ, across-disease contrast.

**Decided:** _pending_
