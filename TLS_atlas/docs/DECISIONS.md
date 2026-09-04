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

**Status: DECIDED 2026-08-17** (dj16, relayed by Shadi) · **Unblocks:** Phase A, WP5, WP6.

**"Joint" means using BOTH representations together — the H&E image embedding and the
expression embedding. No learned fusion was intended.**

So operationally: **concatenate** `image_emb_{scale}` and `st_emb_{scale}` → 512 + 512 = 1024
dimensions. There is no separate fused dataset in the bank to look for, and none needs
recomputing from the checkpoint. The earlier worry that this might require a GPU campaign is
resolved — it does not.

### This makes the V6 baselines fall out naturally

| arm | dims | asks |
|---|---|---|
| `image_emb_macro` only | 512 | what does the H&E alone see? |
| `st_emb_macro` only | 512 | what does expression alone see? |
| **both, concatenated** | **1024** | does using both beat either? |

If the 1024-D arm beats both 512-D arms, that **is** the SIGMMA value proposition —
demonstrated rather than asserted. If it does not, that is equally worth knowing early.

### Two implementation points that change results if ignored

1. **L2-normalise each 512-block before concatenating.** If the two have different magnitudes,
   the larger dominates every distance and the second modality contributes nothing. Worth
   verifying whether the bank already stores them unit-norm — `encode_he_crop` normalises its
   output, but whether that held when the bank was written is unverified. Check `np.linalg.norm`
   on a few rows of each dataset.
2. **The assembled AnnData files cannot answer this.** `assemble_tls_anndata.py` fetches
   `st_emb_{scale}` only, so every `*_pooled.h5ad` and `*_tiles.h5ad` is **ST-only**. All joint
   work must read from the bank directly. `tile_level_analysis.ipynb`'s `bank_section()` and
   `q1_separability.py`'s `fetch_joint()` both do this.

**Implemented:** `q1_separability.py --key image_emb_macro,st_emb_macro` (default), and
`EMB_KEYS` in `tile_level_analysis.ipynb`. Pass a single key for either baseline arm.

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

### Per-tissue expectation — VALIDATES the caller, never filters it

Three categories, not two: **developmental lymphoid organ**, **lymphoid aggregate**, **TLS**.
"Detected/section" is what the current relative-threshold detector found (2026-08-14), for
comparison against expectation.

| Tissue | Aggregates? | TLS? | Detected/section | Note |
|---|---|---|---|---|
| Lung | strong | yes | 58.0 | iBALT, peribronchial/perivascular. Highest in corpus |
| Liver (AIH/PBC/PSC) | strong | yes | 22.2 | Portal aggregates; germinal centres described in PBC |
| Renal cell carcinoma | yes | yes - best evidenced | 5.7 | TLS prognostic for immunotherapy response; B cells measured (24,542 + 27,419 plasma) |
| hest_IDC | yes | yes | 45.0 | 4 sections only |
| hest_LUAD | yes | yes | 23.0 | 2 sections |
| hest_PAAD | yes | yes | 6.3 | 3 sections |
| hest_SKCM | yes | yes | 5.0 | 2 sections; TLS prognostic in melanoma |
| Pancreas | context-dependent | context-dependent | 4.9 | Peri-ductal / islet, if pancreatitis or T1D |
| Adrenocortical carcinoma | probably some | plausible, thin | 4.7 | Immune-poor, 6 sections |
| Glioblastoma | weak - perivascular cuffs | doubtful | 6.9 | CNS immune-privileged, immune-cold |
| CTCL | confounded | confounded | 6.3 | T cell lymphoma - the infiltrate IS the tumour |
| Skin (AD/Pso) | yes, T-only | **no - measured** | 2.2 | 80 B cells in 910,640 (see DATA_SUMMARY). T cell diseases |
| Pediatric ovary | yes | plausible | 7.1 | **CORRECTED 2026-08-14 (Carlo): ovarian tissue from children WITH METASTASIS, CAF-rich. It is cancer, not developmental tissue.** Explains the 7.1 rate |
| Whole embryo | **developmental category** | no - definitionally | 1.4 | See below |

**Rank order is reassuring** - lung highest, embryo lowest - so the detector is not producing
nonsense. It is measuring on a within-section relative scale, so only the ranking is
meaningful, not the absolute counts.

### whole_embryo is the reference implementation, not just a negative control

TLS and SLO formation share a chemokine/signalling logic — LTi-LTo, LTbetaR, and CXCL13 /
CCL19 / CCL21 organising the B and T zones — but Schumacher & Thommen are explicit that the
cellular components are at least partially different. State this as **resemblance, not
identity of programme** (see the literature notes above).

So embryo is not merely "not TLS" - it is the blueprint TLS copies. Which makes one result in
the central figure very strong:

> If the embryonic lymph node anlage lands near tumour TLS in the SIGMMA joint embedding,
> ectopic lymphoid aggregation demonstrably reuses the developmental programme - across organs
> and across contexts, visible in one embedding.

Keep whole_embryo in, labelled as its own category.

### Literature basis — read 2026-08-14 from the two PDFs

**TLS2 = Schumacher & Thommen, "Tertiary lymphoid structures in cancer", Science 2022 (PMID 34990248).**
Covers the mechanism in depth:
- SLO formation begins in embryogenesis: LTi cells (CD4+CD3-CD45+ ILCs from fetal liver
  precursors, RORgt+ Id2+) colonise lymph node anlagen; clustering drives SLO formation via
  LTalpha1beta2/TNF binding LTbetaR/TNFR1 on mesenchymal LTo cells; that induces adhesion
  molecules (VCAM1, ICAM1, MAdCAM1, PNAd) and the homeostatic chemokines CCL19, CCL21, CXCL13.
- Zones form because CCL19/CCL21+ FRCs and CXCL13+ FDCs guide CCR7+ and CXCR5+ lymphocytes.
- **Important qualification.** They frame "same molecular factors" as the *initial* view, and
  state the cellular components are at least partially different, with precipitating events
  only partly understood; TLS induction may not always require lymphotoxin. So the
  recapitulation model must be stated as **anatomical and chemokine resemblance, not identity
  of programme**. (An earlier draft of this file overstated it.)
- **Definition that settles the embryo question by citation:** TLS arise *postnatally* in
  nonlymphoid tissues and are not present under physiological conditions — they form in
  chronic inflammation (autoimmunity, allograft rejection, chronic infection, cancer).
- **iBALT** is named as a lung TLS type, inducible by IL-17 from T cells driving CXCL13 and
  CCL19 in stromal cells, lymphotoxin-independently. Direct support for the lung expectation.
- **Different chemokines induce structurally different aggregates** in murine models: CXCL13
  alone gives B aggregates lacking FDC networks; TNF/CXCL12 give small lymphocytic infiltrates;
  CCL19/CCL21 give another composition. So "aggregate" may not be one thing on a maturity axis
  but several chemokine-defined types — a hypothesis the WP5 kNN analysis can test.

**TLS1 = Fridman et al., "TLS and B cells: an intratumoral immunity cycle", Immunity 2023 (PMID 37699391).**
Does *not* cover recapitulation (zero mentions of lymphotoxin). What it does give is the
**maturity grading scheme for D4, which matches the existing YOLO E/P/S classes**:
- immature / early TLS: DC-LAMP+ DCs in the T zone, no FDC network
- primary follicle-like (PFL): CD21+ FDCs
- secondary follicle-like (SFL) / mature: CD23+ FDCs plus a germinal centre; requires a
  filamentous FDC network and >50 cells on H&E
Also lists published signatures: CXCL13 alone; the 12-chemokine signature (CCL2/3/4/5/8/18/19/21,
CXCL9/10/11/13); a Tfh signature; and a 29-gene Ig-rich "TLS imprint" derived from ccRCC
spatial data.

**Pre-specified positive control for WP6:** if aggregation is the LTi-LTo chemokine logic, then
CXCL13, CCL19, CCL21 and CXCL12 should be enriched around aggregates across organs. Check they
are on the Xenium 5K panel — if so, recovering them validates the approach before any novel
claim is made.

**Gap:** both papers are cancer-only. For the cross-context framing (development, autoimmunity,
inflammation) a third reference is needed — e.g. Signal Transduction and Targeted Therapy 2024,
"Tertiary lymphoid structures in diseases", and the TLS-in-autoimmunity literature for the
liver AIH/PBC/PSC sections.

### The gradient is the study design

nothing -> developmental lymphoid tissue (embryo) -> disorganised T-only infiltrate (skin
AD/Pso) -> mixed aggregates (pancreas, GBM) -> organised B-containing aggregates / TLS (RCC,
liver, lung, HEST cancers).

Without both ends, "conserved" is unfalsifiable. The testable question the corpus supports:
**do skin's T-only infiltrates sit near the TLS in the joint embedding (same programme,
arrested early) or far from them (a different programme)?**

Practical consequence: **build and validate the WP4 caller on RCC (positive) and skin
(negative)** - both already on disk, no waiting. And liver + lung become the highest-value
missing datasets, since they are the B-rich likely-TLS tissues and together hold 1,748 of
3,432 detections.

### The signature actually used — measured 2026-08-14

`markers.tsv` ships two lists:

- **`lymphoid` (17)** — CD19, CD1D, CD22, CD3D, CD3E, CD4, CD52, CD74, CD79A, CD79B, CD8A,
  CD8B, IL7R, ITGAE, MS4A1, PTGDS, TRBC2
- **`tls` (22)** — the above **plus CR2, CXCL13, CXCR5, FCER2, PDCD1**

Those five extras are the entire organisation axis: CR2 (CD21, primary-follicle FDC) and
FCER2 (CD23, mature FDC) are Fridman's grading markers; CXCL13/CXCR5 are the B-zone chemokine
pair; PDCD1 marks Tfh.

**`detect_tls_section.py` defaults to `lymphoid` and `detect_tls_array.sh` passes no
`--signature`, so all 3,432 detections used the identity-only list.** That is a large part of
why the detector returns T-rich regions rather than organised structures.

Two further problems with `lymphoid`:
- **Contaminants (~1/4 of the list):** CD74 (MHC-II invariant chain — macrophages, DCs,
  inflamed endothelium, many tumours), **PTGDS** (fibroblasts, meninges, **brain** — a likely
  driver of glioblastoma's suspicious 96 detections), CD52 (broad leukocyte incl. myeloid),
  CD1D (myeloid, some epithelium).
- **T cells dominate.** 5 B genes vs 7 T genes looks balanced, but T cells vastly outnumber B
  cells in tissue, so a pure T infiltrate scores nearly as high as an organised follicle —
  exactly what is seen in skin and CTCL.

Against MintFlow's validated module (D11), 7 of 10 genes are in `tls`; the missing three are
**CCL19, CCR7, LTA** — the T-zone organisers and lymphotoxin. All are on the Xenium 5K panel.

### Proposal: two scores, not one

| Score | Genes | Asks |
|---|---|---|
| **Composition** | CD19, CD22, CD79A, CD79B, MS4A1, CD3D, CD3E, CD4, CD8A, CD8B, TRBC2 (contaminants removed) | is this a lymphocyte clump? |
| **Organisation** | CXCL13, CXCR5, CCL19, CCR7, LTA, CR2, FCER2, PDCD1 | is it organised? |

`aggregate` = high composition · `TLS` = high composition **and** high organisation ·
`mature TLS` = plus CR2/FCER2/BCL6/AICDA. Needs no new data; testable against MintFlow's TLS+
ccRCC sections (positive) and skin (negative).

### Would fitting KMeans globally fix it? (asked 2026-08-14)

Partly — and it is worth testing — but it is not the fix.

- **What it fixes:** embryo. Pool the per-bin scores across all sections and embryo's bins,
  all near zero, fall into the low bands. Zero detections.
- **What it does not fix:** `score_genes` is *still computed per section* — it normalises each
  cell against a reference gene set within its own AnnData, which is one section. Two identical
  lymphocytes in different sections can carry different scores before KMeans ever sees them, so
  pooling the clustering pools numbers that are not on a common scale.
- **What it adds:** sections differ in detection efficiency, fixation and segmentation (D9), so
  under a global threshold a well-preserved section produces systematically higher scores —
  "top band across the corpus" can quietly mean "the best-preserved sections", biasing towards
  fresh-frozen over FFPE. The cluster centres also get fit to whichever tissue contributes the
  most bins (lung, 58/section).

Net: global KMeans converts a *within-section* relative threshold into a *within-corpus* one.
Better, cheap, still relative.

**The scale-free fix is an absolute composition rule** — >= N B cells and >= N T cells, or
>= X% lymphoid cells, from the expert annotations. It depends on no score normalisation at all,
so it is immune to both problems.

**Practical design: detect-then-verify.** Keep the relative detector as a cheap high-recall
candidate generator; apply the composition rule as the filter. The detector never needs
rewriting, so Q1 can proceed on the existing 3,432 regions while WP4 is built.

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

**Status: DECIDED 2026-08-14 — resolved, no problem.** · **Blocked:** WP2.

Measured directly from the `var` index of each object:

| Object | genes |
|---|---|
| skin `adata_xenium` | 5,000 |
| skin `xenium_all` | 5,000 |
| ccRCC `adata_st` | 5,001 |
| **intersection of the three** | **5,000** |

Skin and ccRCC use the **same Xenium 5K panel** (ccRCC's file carries one extra gene). There
is no cross-organ gene-space problem between them. **Joint clustering of B/T states is
viable** and the fallback (per-organ states mapped by marker overlap) is not needed.

### Marker availability — checked against the literature-derived sets

| Gene | Role | On Xenium 5K |
|---|---|---|
| CXCL13 | B zone organiser (CXCR5+) | yes |
| CCL19 | T zone organiser (CCR7+) | yes |
| CXCL12 | stromal / plasma-cell tracks | yes |
| **CCL21** | T zone organiser (CCR7+) | **no** |
| LTA, LTBR | lymphotoxin signalling | yes |
| **LTB** | LTalpha1beta2 beta chain | **no** |
| LAMP3 (DC-LAMP) | early/immature TLS | yes |
| CR2 (CD21) | primary follicle-like FDC | yes |
| FCER2 (CD23) | secondary follicle-like FDC | yes |
| BCL6, AICDA | germinal centre reaction | yes |
| MS4A1, CD3E | B and T zones | yes |
| CXCR5, CCR7 | matching receptors | yes |

**Consequence 1 — the WP6 pre-specified control stands.** CXCL13 (B zone), CCL19 (T zone) and
CXCL12 are all measurable. CCL21 is missing, but CCL19 and CCL21 are both CCR7 ligands and
largely redundant as the T-zone signal, so the readout survives. **State the CCL21 and LTB
gaps in methods** rather than passing over them. Both are present in the scRNA references.

**Consequence 2 — D4 grading is measurable in situ.** Fridman's whole maturity scheme
(LAMP3 -> CR2 -> FCER2 + BCL6/AICDA) is on the panel, so WP4 can grade aggregates **directly
from expression** rather than inferring maturity from cell-type composition, and cross-check
against the YOLO E/P/S calls on H&E. This makes WP4 stronger than originally planned.

**Still open:** this is the panel of the *donated* objects. The SIGMMA corpus sections that
`detect_tls_section.py` / `assemble_tls_anndata.py` run on may use different panels —
`audit_corpus.sh` answers that, and those are the sections WP6 will run DE on.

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

---

## D11 — Adopt MintFlow's TLS module score for WP4

**Status:** decided 2026-08-14 · **Blocks:** WP4.

MintFlow (Akbarnejad, Steele, Jafree, Birk, Sallese, Boxall et al., bioRxiv 2025,
doi 10.1101/2025.06.24.661094) validated a TLS in ccRCC Xenium with a 10-gene module score:

**CXCL13, CCR7, LTA, CXCR5, CD8A, CD4, CCL19, CD79A, MS4A1, CD3E**

Published, derived from the same Xenium 5K panel, and combines B zone (CD79A, MS4A1),
T zone (CD3E, CD4, CD8A) and the chemokine/lymphotoxin logic (CXCL13, CCL19, CXCR5, CCR7,
LTA) in one score. **Use it instead of inventing a signature**, and cite it. Keep the current
lymphoid signature and the YOLO E/P/S calls as independent comparators.

Also from that paper, directly relevant to WP6: a **TREM2+ CCR1+ macrophage subset localised
specifically to the TLS**, and CXCR3+ TLS T cells with CXCL9/CXCL10 spatially enriched inside
the structure. Ground-truth TLS+ ccRCC sections are in their Supplementary Fig. 10 - retrieve
that list as the WP4 validation set.

---

## D12 — Frame: use the published work as GROUND TRUTH to validate the SIGMMA space

**Status:** decided 2026-08-14 (Shadi) · **Blocks:** the framing of the whole project.

**The frame is validation, not differentiation.** MintFlow's and Steele et al.'s structures
were derived *without* SIGMMA, so they are an external gold standard. The question is not
"can we also find TLS" but:

> Does SIGMMA's joint embedding recover structures experts defined independently - and then
> connect them across organs in a way single-dataset methods cannot?

Validate first, extend second. This makes the prior work an asset rather than a competitor,
and it is a stronger paper shape. The overlap noted below is therefore the design, not a risk.

Two papers by people in this team already cover, for single tissues, much of what WP2/WP4/WP6
propose:

- **MintFlow** (ccRCC): identified the TLS, resolved TLS Core 1 / TLS Core 2 / TLS Border
  T cell states, found the TLS-associated TREM2+CCR1+ macrophage, analysed the interactions,
  and perturbed them in silico. Those states are exactly the `Annotation_XMic` /
  `Annotation_XInt` / `Annotation_Merged` columns in the objects Carlo shared.
- **Steele et al.** ("Hidden immune memory niches in inflammatory skin diseases", bioRxiv 2026,
  doi 10.64898/2026.03.20.713219): 113 Xenium-5K skin sections, ~5M cells, 26 niches -
  including a **Tzone-like** perivascular niche present in almost all lesional sections, and an
  immune-rich Small_blood_vessel niche whose FRC-like and perivascular fibroblasts express
  **CCL19, CXCL12, CH25H**.

**The differentiator, which must be stated up front rather than discovered at write-up:**
MintFlow models one dataset at a time; the skin atlas is skin-only. SIGMMA places 14 tissues in
one shared embedding. The question only this project can ask is whether structures called
different names in different organs are the *same object*.

### The sharp version of that question, answerable with data already on disk

Skin's Tzone-like niche runs the **T-zone arm** of the lymphoid organiser programme - CCL19+
CXCL12+ FRC-like fibroblasts - while having 80 B cells and no follicle. ccRCC TLS has both arms.

> **Does skin's Tzone-like niche occupy the same region of the SIGMMA joint embedding as the
> T-zone compartment of ccRCC TLS?**

If yes: one T-zone programme deployed in inflammatory skin and tumour TLS, and what skin lacks
is specifically the B-zone/follicle arm. Cross-organ, testable now, and not asked by either
paper.

Supporting gradient within skin: Steele et al. found Tfh-like cells (IL21+, CXCR5+, CXCL13+) in
hidradenitis suppurativa and lichen planus but **not** in AD/Pso - so the Tfh arm is present in
some skin diseases and absent in ours.

---

## D13 — RCC treatment cohorts (partial answer to D10)

**Status:** noted 2026-08-14 (Carlo).

ccRCC spans three cohorts: **naxiva** (experimental anti-vascular agent), **diamond**
(ICB-treated), **aced** (treatment-naive). A genuine treatment axis, and the first real
non-tissue covariate in the corpus. MintFlow's TLS analysis used the treatment-naive arm.
Recover which sections belong to which cohort - `batch_renamed` (CV1-KID-..., CV3-KID-...) is
the likely key.

---

## D14 — Validation design for the SIGMMA space (Phase A)

**Status:** open, to build · **Blocks:** everything downstream. Doable with data on disk.

A demonstration is not a validation. Phase A needs labels, metrics, baselines and negatives.

| # | Test | Ground truth | Passes if |
|---|---|---|---|
| V1 | Does SIGMMA encode the structure at all? | MintFlow TLS tiles, ccRCC | TLS tiles are nearer each other than to random same-section tiles; report kNN purity / AUROC |
| V2 | Does it generalise across patients? | same, patient A vs B | TLS tiles from patient A retrieve patient B's, with same-section neighbours excluded |
| V3 | Niche recovery | Steele et al. **26 skin niches**, 113 sections | embedding separates the 26 classes; Tzone-like recoverable |
| V4 | **Cross-organ retrieval (the novel claim)** | ccRCC TLS as query, all tissues as target | skin Tzone-like and/or liver portal aggregates returned |
| V5 | Negative controls | whole_embryo, non-lesional skin | these do **not** retrieve as TLS-like |
| V6 | **Baselines - this is what makes it a validation** | - | joint SIGMMA beats tile pseudobulk, cell-type composition vector, image-only and ST-only embeddings |

Without V6 the result is "embeddings cluster", which nobody doubts.

**Restructure that follows:**
- **Phase A (validation)** - skin + ccRCC labels already on disk. Blocked only on D2.
- **Phase B (extension)** - the 12 unlabelled tissues, cross-organ retrieval, liver/lung, the
  conserved programme.
- **WP4 shrinks**: where MintFlow and Steele et al. have labelled structures, use theirs. Build
  a caller only for tissues nobody has annotated.

**Two consequences:**
1. **D2 becomes critical, not merely important.** V6 compares joint against image-only and
   ST-only, so all three representations must be identified. dj16's answer now gates Phase A.
2. **The section-ID join is the critical path.** MintFlow and Steele et al. label *cells*;
   SIGMMA embeds *256px tiles*. Validation requires cells -> tiles -> bank rows, so their
   section IDs must map to the bank's `section_id`. Currently Steele et al. use
   `output-XETG00155__0043604__BK24-SKI-27-FO-1-S3__20241010__133127` and MintFlow uses
   `batch_renamed` = `CV1-KID-0-FO-1`. Whether either joins is unknown, answerable today, and
   blocks all of Phase A.

**Honest risk to state up front:** validation can fail. A TLS of 100-500 um spans 1-4 tiles of
128 um, so aggregates may sit near the resolution floor of the macro-scale embedding. If SIGMMA
cannot separate TLS from non-TLS tiles, that is a real result - and far better found in week
two than month three.

---

## D15 — What to actually measure in the SIGMMA embedding

**Status:** decided (design) 2026-08-14 · **Blocks:** WP5, WP6.

A tile = 128 um of tissue = one 512-D vector; all 14 organs share the space. An aggregate
spans 1-4 tiles. Three questions, in order:

| Q | Question | Computation | Fails if |
|---|---|---|---|
| Q1 | Can SIGMMA see aggregates at all? | AUROC / kNN purity for "is aggregate" vs non-aggregate tiles of the same section | resolution too coarse -> try meso scale, or pool tiles per aggregate |
| Q2 | Are aggregates the same object across organs? | for each aggregate tile, kNN **excluding its own section**; report fraction of neighbours from a *different organ* vs a label-shuffled null | organ identity dominates local structure |
| Q3 | What coordinates aggregation? | take each aggregate's **spatial border tiles**, embed them, test whether *those* cluster across organs; then their cell composition (WP1) and DE (WP6) | no conserved niche |

Q3 has a strong follow-up: tiles that resemble an aggregate border but contain no aggregate are
candidate sites of **forming** aggregates.

### Two kinds of neighbour - do not conflate them

| | Meaning | Answers |
|---|---|---|
| **Spatial** neighbours | physically adjacent tiles in the section | what surrounds an aggregate -> **mechanism** |
| **Embedding** neighbours | similar 512-vectors anywhere in the corpus | same structure in another organ -> **conservation** |

The original project brief says "look in the kNN who are the neighbours", which is the
*embedding* sense (Q2). But "discover how lymphoid aggregation is coordinated" needs the
*spatial* sense (Q3). **The strongest design uses both**: take spatial border tiles in every
organ, embed them, and ask whether they cluster across organs. A shared border region in SIGMMA
space *is* the conserved niche, and its composition and markers are the answer.

### Trap: do not harmony-correct over the variable you are testing

`TLS_umap_analysis_all_tissues.ipynb` runs harmony over `disease`, and `disease` == `tissue`
(D10). That corrects out organ. **Showing cross-organ clustering after correcting out organ is
circular** and a reviewer will catch it.

Do one of: (a) no correction — the honest test, since batch effects work *against* a
conservation claim, so surviving uncorrected is strong evidence; (b) correct over patient or
section *within* tissue only; (c) report both and state it. Never (a-as-b) silently.

### Order of work

1. Join aggregate tiles to bank rows (section-ID check — see D14).
2. Q1 on ccRCC alone against MintFlow's TLS: one tissue, known answer.
3. Q2 with section-excluded kNN and a shuffled null, **uncorrected**.
4. Q3 only after Q1 and Q2 hold.

---

## D16 — The H&E modality carries no aggregate signal in this corpus

**Status: SUPERSEDED 2026-08-20 by D24. The claim below is WRONG — it was an artefact of
using a linear probe. Kept for the record; read D24 instead.**
· **Blocks:** what the paper can claim SIGMMA contributes.

Q1 on ccRCC (6,234 tiles, 340 aggregate, 8 sections, leave-one-section-out AUROC):

| representation | AUROC |
|---|---|
| lymphoid fraction (the label — ceiling) | 1.000 |
| `st_emb_macro` 512-D | **0.937** |
| joint 1024-D | 0.905 |
| MintFlow 10-gene TLS score | 0.781 |
| `image_emb_macro` 512-D | **0.533** |
| cell density | 0.493 |

**`image_emb_macro` is at chance.** The H&E embedding carries no detectable signal about
lymphoid aggregates at macro scale.

This is consistent with what the pipeline already recorded: `detect_tls_section.py` notes that
HookNet's H&E TLS head does not transfer to Sanger post-stain H&E (validated 2026-07). Same
corpus, same modality, same task, same failure — two independent methods.

**What is NOT yet established, and why this entry is provisional:**
1. Whether the image embeddings are **degenerate** (near-zero variance, near-identical vectors)
   rather than merely uninformative. Degenerate is a bug with a fix; uninformative is a finding.
   Check per-dimension variance and vector norms on ~3,000 bank rows.
2. Whether 0.533 survives more data. Only 8 of ~50 RCC sections were used, and **305 of the 340
   positive tiles sit in two CV4 sections** — four sections had zero, so only 4 folds ran.
3. Whether `macro` is the wrong scale for H&E. Lymphocytes are small dark nuclei; a coarse
   pooling may wash out exactly the morphology that matters. `meso` / `micro` untested.

**If it holds:** say so plainly to dj16 and Carlo. It changes what "the SIGMMA joint embedding"
can be claimed to do in this corpus, and that conversation is much cheaper now than at
figure-making time.

**Superseded by:** _nothing yet — revise this entry when the checks above are done._

---

## D17 — "Joint" is not supported by evidence (amends D2)

**Status: PROVISIONAL 2026-08-17.** · **Amends:** D2. · **Blocks:** WP5, WP6 framing.

D2 settled that "joint" means concatenating the image and expression embeddings. Q1 now tests
whether that helps:

- ST alone: **0.937**
- joint (1024-D): **0.905**

**Joint is worse than ST alone.** Concatenating 512 uninformative dimensions onto 512
informative ones dilutes — the classifier spreads over more features with the same 340
positives.

Two readings, not yet distinguishable:
- **(a)** the image block genuinely adds nothing (consistent with D16), or
- **(b)** a small-sample effect — with 340 positives concentrated in two sections, adding 512
  noise dimensions costs more than it would with a larger, better-spread positive set.

Reading (b) predicts the gap narrows or reverses on 30 sections. That is a cheap test and
should be run before either reading is adopted.

**What this means if (a) holds:** the honest framing is that the analysis is expression-driven,
with H&E contributing nothing in this corpus. The cross-organ claim survives — it never rested
on the imaging — but "joint embedding" cannot be presented as doing the work.

**Two genuinely good results from the same run, which stand regardless:**
- **Cell density is at chance (0.493).** The result is not a density artefact. This was the
  most likely way it could have been hollow, and it isn't.
- **The ST embedding beats the curated marker panel, 0.937 vs 0.781.** SIGMMA's learned
  representation carries more about lymphoid organisation than the 10 canonical genes.

**Caveat on the 0.937 itself:** it is not independent evidence. Danyial's `level_3_cell_type`
labels are expression-derived, so an expression embedding predicting them is partly
self-confirming. `image_emb_macro` was the non-circular arm, and it failed. Beating the 10-gene
score is the informative part; the absolute number is not clean.

---

## D18 — Grade maturity from genes, not from H&E (amends D4)

**Status: PROVISIONAL 2026-08-18 — implemented, not yet run.** · **Amends:** D4.
· **Blocks:** WP4, and any maturity claim in the paper.

The atlas (Cho et al., *Science* 392:eadz2742) grades every TLS twice, independently:
- **genes** — per TLS, 95th pct of CR2/FCER2 → KMeans(k=2) → E vs mature; then 95th pct
  of BCL6/MKI67 over the mature set → KMeans(k=2) → P vs S
- **H&E** — HookNet-TLS detects, two YOLOv8 classifiers grade

`subtype_tls_section.py` uses only the second. That is the modality D16 shows is at chance in
this corpus and that HookNet already failed on (2026-07, Sanger post-stain H&E). Grading from
photographs, with weights trained on TCGA slides from other centres, is the weakest link in
the pipeline.

**Choice: the gene grade becomes the primary maturity call; the YOLO grade is retained as an
independent comparator, not as the answer.** D16 is the reason — one arm of the comparison is
known to be broken here, so treating the two as equal peers would be dishonest. D4 asked for
two calls and their agreement; that still holds, and disagreement between them is itself
reportable. `grade_tls_corpus.py` prints the crosstab, exact agreement and Cohen's kappa.

**Two caveats, recorded because they will otherwise be forgotten:**
- The atlas rule is **graded on a curve**. KMeans(k=2) always returns two groups, so it
  answers "more mature than the rest of this cohort", never "mature". On a cohort with no true
  S-TLS it still labels some S-TLS. `--rule absolute` (fixed fraction of member cells
  expressing the marker) is the D4-style alternative and is implemented alongside it.
- Because the fit pools every TLS in the study, no section can be graded alone — hence the
  split into a per-section measuring step (`grade_tls_section.py`, array, CPU) and a
  corpus-level fitting step (`grade_tls_corpus.py`, single job).

Scripts: `grade_tls_section.py`, `grade_tls_corpus.py`, `grade_tls_array.sh` (2026-08-18).
Neither has been executed — `py_compile` and `bash -n` only.

**Decided:** _pending — revisit once the ST-vs-YOLO crosstab has been read._

---

## D19 — Signature scoring: `sc.tl.score_genes`, not the atlas's plain mean

**Status: PROVISIONAL 2026-08-18 — reversible by one flag.** · **Blocks:** every detection,
so all 3,432 regions.

The gene *list* matches the atlas exactly. Their `Fig1.sh` does
`cp .../lymphoid.pickle embeddings-tls.pickle` before clustering, so the atlas detects on the
17-gene **`lymphoid`** list — the same list `detect_tls_section.py` defaults to. (`genes.txt` /
`genes_add.txt`, 65/69 genes, are the iStar imputation-protection panel, not a score; they
contain HBB, HBA1/2, HBG1/2, PECAM1, CDH5. Their `TLS_signature/tls/gene-names.txt` is absent
from the released repo, so the 22-gene list is only reconstructible from `markers.tsv`, which
is what `tls_common.load_tls_signature` already does.) **D4's criticism of the `lymphoid`
list therefore applies to the atlas too — it is not a divergence we introduced.**

The *arithmetic* differs. The atlas takes a plain mean of the 17 genes (iStar
`marker_score.py`); ours used `sc.tl.score_genes`, which subtracts an expression-bin-matched
control-gene mean first. Different number per cell, so possibly different blobs after KMeans.
It also sharpens the per-section normalisation problem D4 already records: the control set is
drawn within one AnnData, i.e. one section.

**Choice: keep `score_genes`.** All existing detections used it, background subtraction is the
more defensible statistic on panel data, and re-running is cheap if that turns out wrong.

**Made reversible 2026-08-18:** `detect_tls_section.py --score {score_genes,mean}`, default
unchanged so nothing already run shifts meaning. `mean` is the atlas arithmetic.
`grade_tls_section.py` takes the same flag and must be passed the same value, since it
re-derives TLS membership by re-running detection.

**To reverse:** re-detect the corpus with `--score mean`, then compare region counts per
tissue and the Q1 AUROC against the `score_genes` run. Cost is one array job. Do not mix the
two within a corpus.

**Decided:** _pending._

---

## D20 — The atlas's germinal-centre step measures proliferation, not germinal centres

**Status: MEASURED 2026-08-18.** · **Amends:** D18. · **Blocks:** WP4, and any P-vs-S claim.

First full run of the transcriptomic grader: 998 TLS, 184 sections, 8 tissues;
624 gradeable after excluding 374 TLS on the 253–470-gene panel.
(`grades_st_kmeans.parquet`, job 445210 + 446505.)

**Step 1 (E-TLS vs mature) is sound, and rule-insensitive.**

| | mature | early |
|---|---|---|
| n | 67 | 557 |
| q95 CR2 | 0.328 | **0.004** |
| q95 FCER2 | 0.764 | **0.000** |

silhouette 0.931. The early group is at essentially zero for both FDC markers, so the
split is detected-vs-absent, not a cut through a continuum. **This settles the D4
question for step 1:** the absolute rule finds 70 FDC+ against k-means' 67 — relative
and absolute agree to within 3 TLS, because there is no continuum to threshold.

**Step 2 (P-TLS vs S-TLS) is invalid as implemented.**

| | S-TLS | P-TLS |
|---|---|---|
| q95 BCL6 | 0.149 | **0.173** ← higher in the *negative* group |
| q95 MKI67 | 0.722 | 0.000 |

centroids `[[-0.237, -0.609], [-0.306, 1.654]]` — the BCL6 coordinate is effectively
identical between clusters; MKI67 supplies the entire separation. MKI67 marks any
dividing cell, tumour included, so "S-TLS" here means *sits somewhere proliferative*,
not *has a germinal centre*.

Why it works in the paper and not here: the atlas runs on iStar-imputed Visium, where
imputation smooths sparse genes. On raw Xenium counts BCL6 is too sparse to survive a
95th percentile over member cells, while MKI67 is abundant. This is a porting failure,
not a flaw in the published method.

**Consequences.**
- No P-vs-S claim may be made from the atlas markers. S-TLS n=14 is underpowered
  regardless, so this arm is dead twice over.
- The maturity analysis is **binary — E vs mature (557 vs 67)** — until step 2 is fixed.
- `AICDA` and `LAMP3` are now extracted alongside the four atlas markers so alternatives
  can be tested without re-running the array. AICDA (class-switch recombination) is the
  specific GC marker; LAMP3 marks the DC-LAMP+ DCs defining an early TLS in Fridman's
  scheme (PMID 37699391).
- `grade_tls_corpus.py` now reports each marker's share of the split and warns when one
  marker dominates (>80%) or runs backwards. This failure will not pass unnoticed again.

**Decided:** step 2 stays disabled for claims until an alternative marker pair is
measured. Step 1 is adopted.

---

## D21 — The gene and H&E graders disagree; the gene grade is primary

**Status: MEASURED 2026-08-18.** · **Confirms:** D18. · **Blocks:** WP4, WP5 figures.

The two graders on the same 624 TLS:

| ST \ YOLO | E-TLS | P-TLS | S-TLS |
|---|---|---|---|
| **E-TLS** | 493 | 35 | 29 |
| **P-TLS** | 30 | 19 | 4 |
| **S-TLS** | 5 | 6 | 3 |

exact agreement 0.825, **Cohen kappa 0.257**. E-vs-mature only: 0.841, kappa 0.305.

The raw agreement is flattering — both graders call almost everything E-TLS, so they
agree by default. Kappa is what survives that correction, and 0.26 is fair at best.
Concretely: ST calls 67 mature, YOLO calls 96, and **only 32 are mature under both**.

Combined with D16 (H&E at chance in this corpus, twice, by independent methods), this
is the evidence D18 was provisional on. **The gene grade is the primary maturity call;
the YOLO grade is reported as an independent comparator, not as an alternative answer.**

The disagreement is itself usable: where the two graders differ, the SIGMMA embedding
can arbitrate — does its structure align with the gene call or the image call? That is a
better question than either grader alone and is the design behind the WP5 figure.

**Decided:** gene grade primary. Report kappa and the crosstab in the paper; do not
present the two as interchangeable.

---

## D22 — `score_genes_prop`: a third scoring mode, not a replacement

**Status: added 2026-08-19, OFF by default.** · **Extends:** D19.

Scanpy's `score_genes` draws `ctrl_size` (50) genes from **every abundance group that holds a
marker, regardless of how many markers that group holds**. So if 10 of 17 markers sit in one
group, the marker average is dominated by that abundance range while the control average
weights all occupied groups equally. The background subtraction is therefore only
*approximately* matched.

`score_genes_prop` keeps the same control genes but weights each group's contribution to the
control mean by its share of the markers:

    control mean = SUM_b  w_b * mean(controls in group b),   w_b = (markers in group b) / |S|

Exactly matched by construction.

**Default unchanged, deliberately.** `score_genes` is what every other scanpy user runs and the
atlas uses a plain mean; a third custom variant that silently became the default would leave our
numbers comparable to neither. So this is a flag, alongside `--score mean` from D19.

**Decide it with evidence, not argument.** `check_control_bins.py` prints the per-group marker
and control shares for a section and correlates the two scores:

- **r > 0.99** -> cosmetic. Keep `score_genes`, and record the number so the question stays shut.
- **they diverge** -> the quirk is real, and `score_genes_prop` earns a place in the methods.

Not yet run.

**Implemented in** `detect_tls_section.signature_score()`, which `grade_tls_section.py` and
`plot_section.py` both import — so the three cannot drift apart.

---

## D16 addendum — settled 2026-08-19: healthy embeddings, genuinely uninformative

`decide_d16_d20.sh`, job 474224. Every embedding key, both tissues, all three scales:

| key | `\|v\|` | var (median) | dead dims | mean pairwise cos |
|---|---|---|---|---|
| image_emb_macro (RCC) | 1.000 | 0.00139 | 0 | +0.258 |
| image_emb_meso | 1.000 | 0.00138 | 0 | +0.246 |
| image_emb_micro | 1.000 | 0.00145 | 0 | +0.243 |
| st_emb_macro | 1.000 | 0.00132 | 0 | +0.277 |
| (skin mirrors this exactly) | | | | |

**No dead dimensions anywhere. Pairwise cosine ~0.25, so tiles are genuinely distinct. And the
image embeddings are statistically indistinguishable from the ST ones** — same norm, same
variance, same spread.

So `image_emb_macro` is a well-formed, varied representation that scores 0.533 on the aggregate
task while its ST twin scores 0.937. **Not broken — it simply does not encode lymphoid
organisation.** D16 is a finding to report, not a bug to fix. Tell dj16 and Carlo.

Two by-products:
- **The bank is already L2-normalised** (norm exactly 1.000), so the normalisation in
  `fetch_joint()` and `bank_section()` is a no-op. Harmless; keep it for safety on other banks.
- **Scale is not the rescue** — micro and meso are structurally identical to macro. Still worth
  one Q1 run at micro for completeness, but the structural hypothesis is dead.

---

## D20 addendum — settled 2026-08-19: the inversion was a q95 artefact; the verdict stands

| statistic | BCL6 positive vs negative | BCL6 share of split | MKI67 share |
|---|---|---|---|
| `q95` | 0.149 vs 0.173 — **inverted** | 3% | 97% |
| `frac_pos` | 0.044 vs 0.037 — correct direction | 7% | 93% |
| `mean` | 0.089 vs 0.000 | 41% | 59% |

**The inversion was indeed a q95 sparsity artefact** — `frac_pos` restores the correct direction.
**But BCL6 still contributes only 7%.** Step 2 is a one-marker split on MKI67 under every
statistic, i.e. a proliferation detector, not a germinal-centre detector. D20's conclusion is
unchanged; only its cause was slightly misdiagnosed.

**`--stat mean` is unusable for grading:** 2 mature of 624, kappa 0.006. The zeros drown it.

**Keep `q95`.** Best agreement with YOLO (kappa 0.257 vs 0.182 vs 0.006), and step 1 is sound
either way — silhouette 0.931, with CR2 and FCER2 both contributing (31% / 69%).

**Next for step 2:** replace BCL6, do not tune it. AICDA is the obvious candidate — specific to
germinal-centre B cells, where MKI67 marks anything dividing. `--gc-markers AICDA,MKI67` is the
one-line test.

---

## D23 — Our mature rate is 10.7%; the atlas reports 45.5%

**Status: open 2026-08-19.** · **Blocks:** any claim that our grades are comparable to theirs.

| | E | P | S | mature |
|---|---|---|---|---|
| this pipeline (q95, n=624) | 557 | 53 | 14 | **10.7%** |
| Cho et al. atlas | — | 31.0% | 14.5% | **45.5%** |

A four-fold gap in the same nominal method.

**Leading hypothesis: platform.** The atlas grades **iStar-imputed super-resolution Visium**; we
grade **measured Xenium**. Imputation yields smooth dense values, so the 95th percentile of a
rare FDC marker over a region's cells sits far higher than in Xenium, where most cells have
literally zero counts for CR2. The same threshold therefore calls far fewer regions mature.

If that holds it is a genuine methods finding — the atlas's grading thresholds do not transfer
from imputed Visium to measured Xenium — and it may also explain part of the kappa 0.257
disagreement with the YOLO grader, since a systematically conservative gene grader will
under-call mature relative to one trained on histology.

**Tests:** compare the raw q95 distributions of CR2/FCER2 against the atlas's published values
if available; check whether the gap narrows on the densest sections; and see whether `frac_pos`,
which is scale-free, moves us closer (it does not — 7.1% — which is itself informative).

**Do not present our maturity rates alongside the atlas's until this is resolved.**

---

## D19 RESOLVED — use `--score mean`. score_genes assumes a background a targeted panel does not have.

**Status: DECIDED 2026-08-20** on measurement (`score_sweep.py`, ccRCC, 6,932 tiles, 409
aggregate, 8 sections). · **Supersedes** the D19 default. · **Changes** every detection.

All six variants scored per tile and compared against the expert cell composition — the only
quantity in the pipeline not derived from expression:

| signature | score | rho (lymphoid) | AUROC | rho (B cells) |
|---|---|---|---|---|
| `lymphoid` | **`mean`** | **0.649** | **0.771** | 0.211 |
| `tls` | `mean` | 0.650 | 0.770 | 0.214 |
| `tls` | `score_genes_prop` | 0.402 | 0.589 | 0.302 |
| `lymphoid` | `score_genes_prop` | 0.385 | 0.577 | 0.319 |
| `lymphoid` | `score_genes` | 0.377 | 0.565 | **0.351** |
| `tls` | `score_genes` | 0.225 | 0.517 | 0.314 |

**`mean` beats `score_genes` by 0.229 AUROC.** Not marginal.

### Why — and this is the part that generalises

`score_genes` draws its control from genes of similar abundance, assuming a random draw gives
*uninformative background*. True for a whole transcriptome, where most genes are housekeeping.
**False for a targeted Xenium panel**, where every gene was selected because someone thought it
was informative. The control set is therefore other cell-type markers, and subtracting it
removes real signal.

**Consequence beyond this project: `sc.tl.score_genes` is the wrong tool on targeted panels.**

### The trade-off the B-cell column reveals

`mean` is **best at total lymphocytes (0.649) and worst at B cells (0.211)**. `score_genes` is
the reverse (0.377 / 0.351). `mean` is dominated by abundant genes — CD74, CD3E, PTGDS — which
are T and myeloid; background subtraction strips the "everything is high" component and leaves
relative specificity, where rare B markers live.

**So: `mean` to FIND aggregates, `score_genes` to find B COMPARTMENTS.** Two jobs, two
scorings — which maps exactly onto the aggregate-vs-TLS distinction in D4.

### D4 and D22, in passing

- **D4 (which gene list):** `lymphoid` 0.638 vs `tls` 0.625 — a 0.012 difference, i.e. nothing.
  The five organisation genes do not help *detection*: they are rare, and an unweighted mean
  barely moves for a rare gene. They remain essential for *grading*.
- **D22 (proportional control):** `score_genes_prop` 0.583 vs `score_genes` 0.541 — helps by
  0.042. Real, not cosmetic. But both sit far behind `mean`.

### Caveats

- **370 of 409 aggregate tiles (90%) come from two CV4 sections**; four of eight sections have
  zero or one. The same concentration that limits Q1.
- Every section here carries only **11 of the 17** lymphoid genes — a reduced panel.

### Action

Change the detector default to `--score mean`, and re-run detection. Every existing region was
called with the worse scoring. Until then, do not treat the 3,432 regions as final.

---

## D24 — SUPERSEDES D16. The H&E embedding does carry aggregate signal — non-linearly.

**Status: DECIDED 2026-08-20.** · **Supersedes:** D16 (wrong). · **Softens:** D17.

D16 concluded the H&E embedding "does not encode lymphoid organisation". That was measured with
**logistic regression only**, and logistic regression is linear. Running three classifiers with
different inductive biases over the same tiles, labels and leave-one-section-out folds:

| arm | `logreg` (linear) | `knn15` (local, non-parametric) | `boost` (non-linear) |
|---|---|---|---|
| `image_emb_macro` | 0.533 | 0.660 | **0.760** |
| `st_emb_macro` | **0.938** | 0.743 | 0.918 |
| joint 1024-D | 0.906 | 0.742 | 0.918 |
| *(cell density baseline)* | *0.493* | | |
| *(MintFlow 10-gene score)* | *0.781* | | |

**H&E goes from 0.533 to 0.760 by changing nothing but the model.** Well clear of the density
baseline, and level with a curated 10-gene expression signature. The signal was always there;
the linear probe could not read it.

### How this was caught

Shadi noticed lymphoid separation in the H&E-only tile UMAP, which contradicted D16's
prediction. UMAP is built on **local neighbourhood structure** — exactly what kNN and boosting
exploit and what a linear model misses. The observation was correct and the prediction was
wrong; the classifier sweep was run to adjudicate and confirmed the observation.

**Lesson: a linear probe is the conventional evaluation for a contrastive embedding, but it is
a lower bound, not a measurement.** Reporting it alone under-read the image arm by 0.227 AUROC.

### The real finding, which is more interesting than D16 was

The two modalities encode the same biology with **different geometry**:

- **ST — global and linear.** Best under logreg (0.938); boosting does not help (0.918).
- **H&E — local and non-linear.** At chance under logreg (0.533); 0.760 under boosting.

So **linear probing systematically under-reads SIGMMA's image arm.** That applies to any
evaluation of this embedding, not only to this project — tell dj16.

### Consequences

- **D17 softens.** Under boosting, joint (0.918) ties ST (0.918); under logreg it is below
  (0.906 vs 0.938). Joint never *beats* ST, but with an adequate model it does not hurt either.
  "Adds nothing" rather than "actively dilutes".
- **The HookNet failure is no longer corroborating evidence.** D16 leaned on it; that inference
  is withdrawn. HookNet's H&E head not transferring says something about HookNet, not about
  whether this corpus's H&E contains usable morphology.
- **Every downstream analysis should use a non-linear readout**, or report both. Q2 and Q3
  neighbourhood work built on a linear assumption would repeat the same error.

### Caveats that still stand

- **305 of 340 aggregate tiles (90%) sit in two CV4 sections** (CV4-KID-0-FO-1: 207, and
  CV4-KID-0-FT-1-s3: 98 of only 149 tiles). Four of eight sections hold zero aggregates and a
  fifth holds one, so only 4 folds ran. Every AUROC here is a 4-point mean, not a tight estimate.
  (An earlier draft of this entry said 370/409 — those are the `tile_umap.py` counts, which use
  `--min-labelled 10` against Q1's `--min-cells 20` and so admit more tiles.)
- Boosting is a stronger model and could overfit — leave-one-section-out guards against it, but
  0.760 on 4 folds is not a tight estimate.
- Still to run: the purity numbers from the three-row UMAP, which test whether the H&E structure
  survives batch correction or is partly slide identity.

### D24 addendum (2026-08-20) — the batch-correction check, and a leaky-CV bug it exposed

The open question left above was whether the H&E structure is biology or slide identity.
**It is biology.** Three-row UMAP metrics, computed in the corrected space, not on 2-D coords:

| arm | purity raw | centred | harmony | chance | cross-section raw → harmony |
|---|---|---|---|---|---|
| **H&E** | 0.364 | 0.332 | **0.328** | 0.005 | 0.257 → **0.654** |
| ST | 0.376 | 0.343 | 0.373 | 0.005 | 0.281 → 0.619 |
| joint | 0.391 | 0.358 | 0.374 | 0.005 | 0.225 → 0.621 |

H&E purity falls only 10% (0.364 → 0.328) while cross-section mixing rises **2.5×**. Harmony
removed the slide structure and left the aggregate structure at **66× chance**. Had the
separation been batch, purity would have decayed toward 0.005 as mixing rose.

**The cleanest form of the argument needs no classifier at all:** in the harmony row 65% of
each tile's neighbours are from a *different section*, and aggregate purity is still 0.328.
Aggregate tiles from different slides are each other's nearest neighbours. No train/test
split, nothing to leak. H&E is within 0.045 of ST on purity in every row — **on this metric
the two modalities are near-equivalent**, which is stronger than D24 above claims.

#### Bug found and fixed: `tile_umap.py` reported a leaky AUROC

That table's AUROC column read **H&E 0.976** against Q1's 0.533/0.760. The gap was not a
finding — `tile_umap.py:204` used `cross_val_score(..., cv=5)` with no `groups`. Random folds
put **spatially adjacent tiles of the same aggregate** in both train and test; neighbouring
128 µm tiles are near-duplicates, so the score reported memorisation.

Fixed to `LeaveOneGroupOut` by section, matching `q1_separability.py`.
**0.760 is the honest H&E figure. Do not quote 0.976, and do not quote any AUROC printed by
tile_umap.py before this commit** — every row of every earlier three-row run is inflated
(ST and joint at 0.99 are the same artefact and cannot be compared to Q1's 0.938).

**General rule for this project: any tile-level train/test split must be grouped by section.**
Spatial autocorrelation makes ungrouped CV meaningless on this data. Purity and cross-section
are unaffected — they are split-free descriptive statistics.

### D24 addendum 2 (2026-08-20) — the `centred` row over-corrects; read it as a diagnostic only

The centring arithmetic is correct (`tile_umap.py`: per-section mean subtracted in 30-D PCA space).
What was wrong is the claim attached to it — that it is the mild, hard-to-over-correct option.

**Per-section centring assumes every section has a similar composition.** Subtracting the section
mean removes a pure batch offset only under that assumption. Ours violate it badly:

| section | aggregate |
|---|---|
| `CV4-KID-0-FT-1-s3` | **65.8%** |
| `CV4-KID-0-FO-1` | 11.1% |
| `CV1-KID-0-FO-1` | 2.0% |
| four others | **0%** |

On a 0%-aggregate slide the mean is the background centroid; on a 66% slide it sits near the
**aggregate** centroid. So centring subtracts a different biological quantity from each slide, and
on the lymphoid-rich slide it removes the signal along with the batch. Part of the 0.364 → 0.332
purity drop is therefore signal destruction, not batch removal — I previously read all of it as
the ordinary cost of correcting.

**The expected ordering is reversed on this corpus.** Harmony corrects *within soft clusters*
rather than globally, so it is partly composition-aware and is the SAFER of the two here. The
numbers agree: harmony held purity at 0.328 while more than doubling cross-section mixing;
centring gave up more purity for less mixing. This is the known limitation of global linear
corrections (centring, ComBat) versus MNN-family methods, which were designed to relax the
shared-composition assumption.

**Nothing else is affected.** Harmony is computed from `X_pca`, not from the centred space, so the
three rows are independent. Every D24 claim uses the raw and harmony columns only — purity 0.328 at
66× chance with 65% of neighbours cross-section. **D24 stands unchanged.**

#### Consequences
- **Production correction stays harmony.** `centred` is a diagnostic rung, not a candidate.
- A background-only centring (reference = non-aggregate tiles) would separate batch removal from
  signal destruction — but it needs labels, inherits the arbitrary 0.50 threshold, and for the
  **H&E arm it would import expression-derived information into the image pipeline, destroying the
  non-circularity that D24 depends on**. Acceptable as a one-off measurement on the ST arm; never
  as a feature-generating step.
- **Never feed centred features to a classifier**, for the same reason.

### D2 addendum (2026-08-20) — verified against the SIGMMA paper: there is NO fused embedding

D2 recorded "joint = concatenate, no learned fusion" on dj16's relayed word. Checked against the
paper itself (`~/Downloads/SIGMMA.pdf`). **The conclusion is correct; the reason is much stronger.**

SIGMMA is a **two-tower contrastive model**. §3: an HE image encoder `f()` and an ST graph encoder
`g()` yield `z_I = f(I)` and `z_S = g(S)`; the objective is to *jointly optimise* the two encoders
so paired embeddings are **aligned in a shared latent space**, via bidirectional InfoNCE
(matching `contrastive_temperature: 0.07` in `tls_common.sigmma_model`).

So "joint representations" in the paper means the encoders are jointly *optimised* into a *shared*
space — **not** that a third fused vector exists. Two outputs per tile per scale, and the bank's
`image_emb_*` + `st_emb_*` is the complete set. There is nothing to go looking for.

#### This reframes two other decisions

- **D17 becomes a prediction of the architecture, not an empirical oddity.** The training objective
  actively pulls `z_I` and `z_S` together for the same tile, so the two are redundant by
  construction and concatenation appends a near-copy. Joint losing to ST at all three scales
  (0.949/0.961, 0.932/0.934, 0.905/0.937) is the model behaving as designed.
- **D24 gains a mechanism.** The H&E encoder was explicitly trained so its output sits near the
  matching expression embedding. It carries lymphoid signal because it was optimised to. The
  surprising number was always 0.533, not 0.760.

#### A fusion that IS valid here, and is worth testing

Because both vectors occupy the **same** space — unlike a concat of unrelated spaces — the mean is
meaningful: `z = normalize(z_I + z_S)`, 512-D rather than 1024-D. Two aligned views of one tile,
averaged, which may denoise rather than dilute. One-line change to `fetch_joint`. **Untested.**

#### What micro/meso/macro actually are — corrects an earlier claim of mine

§5.2: cells are gridded into `b x b` blocks and graph edges are allowed **only within a block**,
never across, with **b = 1 macro, 2 meso, 4 micro**. The scale therefore sets the **graph receptive
field inside the tile**, not the tile size — the tile is always 256 px = 128 um.

I had described the scales as "three levels of abstraction, not three fields of view". The tile size
part is right, but for the ST arm it genuinely is a receptive-field change, just *within* the tile.
Corrected in `make_auroc_table.py`.

This agrees with the scale sweep: aggregate detection is about local lymphocyte packing, so the
fine-grained graph (b=4, micro) wins for expression at 0.961.

### D24 addendum 3 (2026-08-20) — the fold statistic was wrong: use POOLED, not the mean

Every Q1 AUROC to date is an **unweighted mean over leave-one-section-out folds**. On this
corpus that is not a detail, because the folds hold wildly unequal evidence:

| held-out section | test tiles | positives | weight in the mean |
|---|---|---|---|
| `CV4-KID-0-FO-1` | 1,864 | 207 | 25% |
| `CV4-KID-0-FT-1-s3` | 149 | 98 | 25% |
| `CV1-KID-0-FO-1` | 1,662 | 34 | 25% |
| `CV3-KID-0-FT-3-s3` | 588 | **1** | **25%** |

**A fold with one positive tile carries the same weight as one with 207.** That fold's AUROC is
a single draw — "what fraction of 587 negatives did this one tile outrank" — approximately
uniform, sd ~0.29. At 1/4 weight it injects roughly **0.07** of noise into every reported number.

**So the noise floor on absolute AUROCs is ~0.07, not the ~0.03 I had been quoting.** Paired
comparisons between arms are better behaved, since all arms share the same folds and the same
lone tile, but that fold remains a coin flip contributing to any difference.

#### What this does and does not touch

- **D24 is safe.** H&E 0.533 → 0.760 is +0.227, far outside 0.07, across three classifiers.
- **D17 is safe.** Joint loses to ST at all three scales — three consistent replications.
- **The scale ranking is NOT safe.** micro-vs-macro gaps of ~0.024 sit inside the noise floor.
  D25 must not be written as "micro is better" on this evidence; the 6-of-6 consistency of the
  sweep is the real argument, not any individual gap.

#### Fix

`q1_separability.py` now reports **pooled out-of-fold AUROC** as the headline: ranking every
out-of-fold prediction together so each tile counts once and sections contribute in proportion
to their size. The unweighted mean and a positives-weighted mean are reported alongside, plus a
**per-fold table** flagging any fold with <5 positives, so the fragility is visible in the report
rather than argued about afterwards.

Pooling has its own caveat, stated in the docstring: per-fold models are calibrated slightly
differently, so pooling mixes score scales. Where pooled and mean disagree, the mean is the
fragile one here.

**Every number in `results/q1/` predates this change and is the unweighted mean.** Re-run
`q1_scales.sh` to regenerate; the PDF picks the pooled column up automatically.

---

## D25 — The pipeline decisions from the 2026-08-21 group meeting

**Status:** decided (group) 2026-08-21 · **Supersedes** the provisional block in
[PLAN.md](PLAN.md) · **Blocks:** WP4, WP5.

Agreed shape: detect aggregate-enriched tiles → subset to those regions → pull micro/meso/macro
embeddings → summarise per aggregate → compare across tissues.

| | Decision | State |
|---|---|---|
| **A** | No batch correction during detection. Aggregate presence is a patient/section property, so a robust score should recover it uncorrected. | in force |
| **B** | Stratify every metric by section **and patient**. | **unmet** — `q1_separability.py:211` groups by section only; `patient_id` is absent for ccRCC (blocked on dj17) |
| **C** | Correction deferred to the cross-tissue comparison, and then only over patient/section *within* tissue. Never over disease or tissue (D15 trap; `disease == tissue` per D10). | in force |
| **E** | External validation on the Science-cohort H&E, scored against a null, is the headline figure. Requires an image-only detector, which does not exist yet. | to build |
| **F** | Cell-type definitions first, then TLS-callable tiles, then tissue selection. One manual curation step is accepted as necessary, not a flaw. | in force |
| **H** | This figure is pipeline and proof of concept; the discovery lives in the companion figure. | in force |

Two points recorded against A. It conflicts with the 2026-08-19 analysis plan, which opened
with "batch correction first, before any of this analysis" — the two reconcile only if that step
belongs to the cross-tissue stage (C). And the room accepted "harmony destroys the signal"
without the D24 addendum 2 confound caveat: sections run 0–65.8% aggregate, so the section mean
is confounded with biology and harmony is the *safer* arm here. Neither was settled.

Evidence: `notes/meetings/2026-08-21-sigmma-group.md` (auto-transcript, speaker labels
mis-attributed, reconstructed by content), `docs/PLAN.md`.

---

## D26 — Validation has three separate legs; one must not stand in for another

**Status:** decided (framing) 2026-08-21.

"Is the detection validated?" has three different answers, and they have been conflated in
conversation more than once:

| leg | what it tests | script | state |
|---|---|---|---|
| **score** | the continuous per-tile signature score vs expert cell composition | `score_sweep.py` | done — AUROC 0.771, rho 0.649 (`lymphoid` + `mean`) |
| **regions** | do the detected regions land on expert-annotated lymphoid areas | `validate_detections.py` | script written 2026-08-21, first run unread |
| **embedding** | can the embedding separate aggregate tiles | `q1_separability.py` | numbers exist but are the wrong statistic (D24 addendum 3) |

The score leg does **not** cover the regions leg: `score_sweep.py` never touches the detector's
output, so KMeans-keeps-top-cluster, 8-connectivity and the 10,000 µm² floor are untested by it.
Until the regions leg is read, "the detector works" rests on the score plus one by-eye section
(the MintFlow TLS slide, where our detection recovers the same region and it is visible in H&E).

A fourth thing is not validation at all and should never be quoted as such: the 3,432 regions
on disk were called with `--score score_genes` (0.565), not the `mean` D19 resolved to (0.771).

Evidence: `results/score_sweep.md`, `results/q1/*.md` (none contains "pooled"),
`validate_detections.py`.

---

## D27 — The detector calls ~42% of a slide, so the stage-5 "clusters by organ" result is about the detector, not about aggregates

**Status:** measured 2026-08-24 (`pipeline_A_all_stages.ipynb`, commit `4fbcebe`, 12
bank-labelled sections, cancer scope) · **Blocks:** WP4, WP5 · **Amends** D4 and D15.

### The measurement

Tile labels on `NCBI783`, every tile of the slide:

| label | share |
|---|---|
| core (aggregate interior) | 11.6% |
| rim (aggregate edge) | 30.6% |
| ring (collar outside) | 22.9% |
| background | **34.8%** |

**42% of the slide is inside a detected region.** The region score spans 0.24–0.33 — a shallow
gradient being sliced, not structures being found. Region size: median **6 tiles**, mean 11,
max **257** (~4.2 mm²). 0% are single-tile; 72.9% span 5 or more.

### Two consequences

**1. D15's sizing assumption is wrong for this corpus.** D15 says "an aggregate spans 1–4 tiles,
so it may sit at the resolution floor". Measured, the floor is not the problem: only 1.2% of
regions have a bounding box smaller than one tile. The regions are far too *large*, which is the
opposite failure and follows directly from D4's relative threshold (top KMeans cluster of 5 is
always kept).

**2. The stage-5 result cannot be read as biology yet.** Across all nine representations and
both comparison methods, aggregates cluster **by organ**: different-tissue neighbour fraction
0.105–0.196 against a shuffled null of 0.755, z from −83 to −188, with clean per-tissue islands
in the UMAP and no matching structure in the `n_tiles` or `coherence` panels (so not a size or
coherence artefact). But if a "region" is 42% of a kidney slide, its embedding is largely
*kidney*, and organ clustering follows by construction. **This is a measurement of the detector.**

### Recorded because they are stable orderings, not noise

- **Energy > mean in all nine representations** (ST macro 0.156 vs 0.129). The set comparison
  crosses tissue slightly more than the mean, so an aggregate's internal spread carries
  organ-independent information that mean-pooling destroys.
- **H&E 0.17–0.20 > ST 0.11–0.16 > joint 0.105–0.128.** Expression *defines* an organ;
  morphology is the least organ-bound modality. This is an argument for path B on scientific
  grounds, not only as an external-validation device.

### What follows

Re-detection is now the blocking item, not a refinement: **blob mask + `--score mean` (D19) +
per-region p-value against a rotation null + an absolute floor on B/T counts**, in one pass,
then re-run subtype, grade, assemble, and this notebook. Store the statistic, not the decision —
`p_value`, `mass`, `n_B_cells`, `n_T_cells` as columns — so changing the cutoff never requires
another corpus re-run.

Until then, stage 5c (`4fbcebe`) is the interim test: compare `aggregate − its own ring` instead
of absolute position. It removes organ context without ever using a tissue label, so it is not
the D15 circularity trap.

Evidence: `results/run2.ipynb`, `results/stage5_cross_tissue.csv`,
`results/plots/pipeline/stage2_tilemap_NCBI783.png`, `stage5_agg_umap.png`.

### D27 addendum (2026-08-24) — removing local context recovers half the cross-organ signal, then plateaus

Stage 5c, `pipeline_A_all_stages.ipynb`. Absolute and contrast computed on the **same** 347
aggregates (a ring exists only in the 12 bank-labelled sections), so the only difference between
rows is whether each aggregate's own collar was subtracted.

| representation | absolute | contrast r=1 | contrast r=2 | null |
|---|---|---|---|---|
| H&E micro | 0.355 | 0.473 | 0.453 | 0.632 |
| H&E meso | 0.351 | 0.463 | 0.459 | 0.632 |
| **H&E macro** | 0.329 | **0.479** | 0.464 | 0.634 |
| ST micro | 0.212 | 0.364 | 0.370 | 0.633 |
| ST meso | 0.215 | 0.387 | 0.391 | 0.638 |
| ST macro | 0.225 | 0.419 | 0.418 | 0.637 |
| joint micro | 0.212 | 0.407 | 0.397 | 0.633 |
| joint meso | 0.218 | 0.415 | 0.406 | 0.634 |
| joint macro | 0.220 | 0.433 | 0.427 | 0.634 |

**1. The contrast closes about half the gap to chance, in all nine.** ST macro
(0.419−0.225)/(0.635−0.225) = 47%; H&E macro 49%. z improves from −25.6 to −10.0 (ST macro) and
−18.5 to −6.9 (H&E macro). Same direction in every representation, so it is not a quirk of one
scale or modality.

**2. A wider collar adds nothing.** r=2 versus r=1 across the nine: six slightly down, three
slightly up, mean change −0.006. One tile (128 µm) of collar already holds all the removable
local context. So the residual is **not** context we failed to capture, which was the competing
explanation.

**3. H&E is the least organ-bound modality, for the fourth independent time.** Best cell in the
table is H&E macro with contrast: 0.479 against a null of 0.634, z −6.9, versus ST macro at
z −10.0. Expression *defines* an organ and carries that identity whether or not we want it;
morphology carries much less. This makes path B a scientific choice, not only a validation
device.

### What may still be said, and what may not

**May be said:** roughly half the apparent organ specificity of lymphoid aggregates is the tissue
they sit in rather than the aggregates themselves; the remainder is not explained by a wider
tissue context.

**May NOT be said:** that aggregates are conserved across organs. z −6.9 at best is well below
chance.

### Caveats that bound this result

- **347 aggregates, 5 tissues, no RCC**, and `hest_IDC` is 52% of the subset. The absolute figure
  in the main D27 entry used 997 across 8. Raising `MAX_SECTIONS_BANK` is a prerequisite before
  this goes in a figure.
- **Both collars surround over-called regions.** With a region covering 42% of a slide, an r=1
  and an r=2 collar resemble each other by construction, so finding 3 does not prove the ring is
  a good reference — only that more of the same reference does not help. Settled only by
  re-detection.

---

## D28 — Define aggregates by cell composition, not by fixing the detector

**Status:** decided 2026-08-25 (meeting with Carlo) · **Supersedes** the detector-first ordering
in [PLAN.md](PLAN.md) · **Amends** D4, D27 · **Makes D8 blocking.**

### The change

Stop trying to make the detector correct. Take its regions as **candidate locations only**, and
define what an aggregate *is* from the cells inside it.

New order:

1. **Cell level.** PCA over cells → cluster → annotate **broad types** (T, B, plasma, myeloid,
   stromal, epithelial/tumour) from markers.
2. **States.** Subset each broad type, PCA *within* that subset, cluster again → states
   (CD4 / CD8 / Treg / Tfh; naive / GC / memory / plasmablast).
3. **Iterate back.** Re-check the broad calls with the states in hand. Cells that move between
   broad types on the second pass are the ones to inspect. Manual and curated, not automated.
4. **Then tile level.** Only once types and states exist: micro / meso / macro, and the **360°
   surroundings** of an aggregate, to ask what is specific about them.
5. **In parallel, composition vectors.** Represent each aggregate tile by its cell makeup
   (`[frac_T, frac_B, frac_plasma, ...]`) and analyse that directly.

### Why

D27 measured the detector calling ~42% of a slide, with regions to 257 tiles. Fixing that means
a mask, `--score mean`, a per-region p-value and an absolute floor, then re-running detect →
subtype → grade → assemble → the notebook — a large effort with an uncertain payoff, since even
a corrected relative threshold does not define the object.

Composition *is* the definition the paper needs. It is also what D4 asked for: aggregate as the
primary object, TLS as its organised subtype, distinguishable only by what cells are present and
how they are arranged.

### The corpus consequence, which is the expensive part

Cell-level work needs **cell-resolved** data. That changes which tissues can take part:

| tissue | under D28 |
|---|---|
| renal_cell_carcinoma, skin | usable now, annotation in hand |
| CTCL | already annotated by cs59; object requested 2026-08-25 |
| liver | requested from Zichen 2026-08-25 |
| glioblastoma, pancreas | requested; pancreas is fetal and embargoed to 12 samples, so a calibration control rather than a cohort |
| **hest_IDC / LUAD / PAAD / SKCM** | **probably excluded.** If HEST is Visium, a row is a ~55 µm spot of 1–10 cells and cell typing has no meaning there |

**This is why D8 stops being an open question and becomes blocking.** The four `hest_*` tissues
are 225 of the 347 aggregates (65%) in the stage 5c subset, and may be 0% of the D28 corpus.
Verify the platform before scoping anything around them: Xenium gives ~10^5 irregularly spaced
cells and a ~5,000 gene panel; Visium gives ~10^3 points on a ~100 µm lattice and whole
transcriptome.

Annotation requests are therefore now the **critical path**, ahead of any analysis.

### Panel limits that shape the state vocabulary (decide before, not after)

From the runbook: **no `CCL21`, no `JCHAIN`, no immunoglobulin genes at all, no `PTPRC`**. So
plasma cells run on `MZB1`/`XBP1`/`SDC1`; class switching is not measurable and `AICDA` is the
closest proxy; T-zone chemokine logic runs on `CCL19` + `CXCL12` + `CXCL13` only.

### Parked, not deleted

Re-detection (mask + `--score mean` + p-value + B/T floor), stage 5d's purity sweep and
`contrast_vs_raw.py` are the fallback if the annotation does not arrive. Keep them runnable.

**D27 and its addendum stand.** "The detector calls 42% of a slide" is the justification for
D28, and the contrast result (half the organ specificity is local tissue context, and a wider
collar adds nothing) remains a methods finding independent of which route is taken.

---

## D29 — The corpus was never the constraint: 450 sections across 14 tissues, all resolvable

**Status:** measured 2026-08-28 · **Answers the data half of D1** · **Blocks nothing further.**

`build_corpus_sections.py` skipped every bank not in `tc.cancer_tissues`. That single filter,
not any property of the data, is why liver, lung, pancreas, pediatric_ovary, skin and
whole_embryo had no manifest row — and therefore no `spatial_h5`, no countable cells, and no
way into the ~23 scripts that begin with `tc.load_corpus()`.

Removing it (`--all-tissues`, written to `<out_root>/corpus_sections_all.csv`):

| | before | after |
|---|---|---|
| sections | 184 | **450** |
| tissues | 8 | **14** |
| sections with no H&E path | — | **0** |
| sections with no spatial_h5 | — | **0** |

Per tissue: CTCL 78, skin 84, pediatric_ovary 55, renal_cell_carcinoma 54, pancreas 51,
liver 40, adrenocortical_carcinoma 22, whole_embryo 20, glioblastoma 19, lung 16, hest_* 11.

### Why this matters more than the count

**Lung and liver are the two tissues most likely to carry lymphoid aggregates**, and both were
invisible. Lung is 30.5% lymphoid with 1.5M B cells (D-lung note, 2026-08-28); liver is
autoimmune and cholestatic disease and the only tissue with `patient_id` — 32 of its 40
sections carry real clinical labels, against 0 elsewhere. Meanwhile two of the four cancer
tissues that survived the panel cut have since been ruled out on composition: skin (~80 B
cells) and adrenocortical (0.94% lymphoid).

So the corpus that could actually support the paper's claim was excluded by a scoping decision
made when the project followed the atlas's malignant-only restriction.

### How to use it

`tls_common.corpus_csv` now honours a `TLS_CORPUS` environment variable, so any script can read
the wider index for one run without editing it:

    TLS_CORPUS=/lustre/scratch126/cellgen/lotfollahi/ss69/TLS/corpus_sections_all.csv \
        python slide_inventory.py ...

The default is unchanged, so nothing switches over implicitly. **Filter at the point of use**,
not in the index: `df[df.tissue.isin(tc.cancer_tissues)]`, or the `--scope` / `--tissues` flags
several scripts already carry. An index should describe what exists; what to analyse is a
choice that belongs where it is visible.

### Two defects found on the way

- **451 rows for 450 sections.** One pancreas `sample_name` matches two manifest rows, so the
  merge duplicates it. `load_corpus()` now warns rather than double-counting silently.
- **The old script wrote to `zh4`'s directory**, against the rule in `tls_common` that this
  project writes only under `ss69`. It now refuses any path containing `zh4`.

### What is still not fixed

`disease` still falls back to `tissue` wherever the liver merge gives nothing (D10). The new
`disease_is_real` column marks which labels are genuine: 32 rows, all liver. And `patient_id`
still exists only because someone wrote a liver-specific merge — nothing about the other
tissues prevents the same three lines, which is what decision B of D25 needs.

---

## D30 — Only two annotated tissues have a B compartment: lung and ccRCC

**Status:** measured 2026-08-30 (`manual_labels_by_tissue.py`) · **Narrows D28's corpus** ·
**Blocks:** WP1–WP3 scope.

Every manual annotation we hold, counted over its full label vocabulary:

| tissue | labelled cells | labels | lymphoid | **B cells** | plasma |
|---|---|---|---|---|---|
| **lung** (cellassign) | 28,335,185 | 38 | 29.4% | **1,548,252** | 2,310,087 |
| **renal cell carcinoma** (manual) | 3,092,679 | 24 | 15.0% | **24,542** | 27,419 |
| glioblastoma (label transfer) | 3,059,529 | 24 | 0.27% | **0** | **0** |
| skin (manual) | 910,640 | 92 | 2.6% | **80** | 851 |
| adrenocortical (broad) | 76,160 | 5 | 0.94% | **0** | **0** |

**A lymphoid aggregate requires a B compartment.** Three of the five have none, across four
million annotated cells between them. They cannot support the aggregate analysis, whatever
else they offer, and should be treated as controls or dropped rather than carried as cohorts.

### The glioblastoma zero is not the same kind of zero

Its labels are glioma cell states — `AC-progenitor-like`, `OPC-like`, `Hypoxic`,
`NPC-neuronal-like` — with `Myeloid` and `Endothelial` the only non-tumour categories. That
annotation was built to resolve tumour states, not immune cells, so the zero reflects what was
asked of it. Skin and adrenocortical had the chance to call B cells and found 80 and 0
respectively; those are statements about the tissue.

### What this leaves

**Lung and ccRCC.** Lung by a wide margin: 1.55M B cells and 2.31M plasma cells, and the only
tissue where every section carries detected regions (`zero_regions` = 0 of 16). ccRCC has a
real but modest compartment at 24,542 B cells, and it is the tissue with by-eye TLS
confirmation and the MintFlow characterisation.

**Liver remains the outstanding question.** It is the third tissue where aggregates are
expected on disease grounds, it has 40 full-panel sections, 10.1M cells and the only
patient_id in the corpus — but its annotation object has `L2_annot` and `L3_annot` empty, so
its B compartment is unmeasured. Getting a usable liver annotation is now worth more than any
other outstanding request.

### Consequence for the cross-tissue claim

A conservation claim needs several tissues. Two confirmed, one unmeasured, and CTCL still
blocked on permissions. If liver comes good the corpus is three; if not, the cross-organ
framing may have to narrow to a lung-versus-kidney comparison, which is a different and much
smaller paper. Worth raising with Mo and Carlo before more analysis is built on the assumption
of breadth.

### D30 correction (2026-09-01) — the adrenocortical numbers were from a truncated file

The csv had not finished downloading when it was counted, twice. Complete file:

| | as reported in D30 | actual |
|---|---|---|
| cells | 76,160 | **472,111** |
| samples | 6 | **9** |
| lymphoid | 714 (0.94%) | **14,297 (3.03%)** |

Labels: Tumour C1A 35.4%, Tumour C1B 30.9%, Myeloid 17.5%, Fibroblast/Endothelial 13.2%,
Lymphoid 3.0%. The 9 samples now match the 9 marked `Included_In_Study` in the sample sheet.

**And "0 B cells" was the wrong claim regardless.** The annotation has a single
undifferentiated `Lymphoid` class, so B cells are **unresolved**, not absent. That is a
different statement: skin looked for B cells across 92 labels and found 80; adrenocortical
never looked. Whether it could support aggregate work is unknown, not settled.

**Lesson worth keeping:** check a downloaded file's size and checksum before counting
anything from it. Both ACC counts in this project came from partial files.

---

# The TERRA-like archetype analysis — D31 onward

Everything below concerns one experiment: reproducing TERRA's Fig. 6 archetype method
(Birk et al., bioRxiv 2026, doi 10.64898/2026.07.29.741565) for lymphoid aggregates instead
of macrophages. The procedure stage by stage against theirs is in
[ARCHETYPE_PLAN.md](ARCHETYPE_PLAN.md); the cohort choice is in
[ARCHETYPE_SUBSET.md](ARCHETYPE_SUBSET.md); the label mapping is
[CELLTYPE_MAP.tsv](CELLTYPE_MAP.tsv).

## D31 — Two levels: `category` is the comparison unit, `state` is the resolution

**Status:** decided 2026-09-04 · **Governs every row of** `CELLTYPE_MAP.tsv`.

Eight donated vocabularies have to become one feature space. The mapping has two levels and
they do different jobs, which is the thing to hold onto when a mapping call feels lossy:

| level | job | rule |
|---|---|---|
| `category` | the cross-organ comparison unit | must exist in **every** tissue being compared, or the feature is uncomparable |
| `state` | fine resolution within a category | Leiden sub-clusters, pooled across tissues; where the detail lives |

Mapping `Classical monocyte` to the macrophage *category* therefore loses nothing: it stays a
distinct *state*, and `source_label` keeps the donated word verbatim. Promoting it to its own
category, by contrast, would make it NaN in ccRCC, where no monocyte label exists — and NaN
is indistinguishable from "this cell type is absent here".

**Consequence:** a label is promoted to its own category only if it recurs across all core
tissues. Measured over lung / CTCL / ccRCC / skin:

| candidate | recurs in | outcome |
|---|---|---|
| lymphatic endothelium | **4 of 4** (312,134 / 40,419 / 39,352 / 8,970) | **own category** |
| monocyte | 3 of 4 (absent in ccRCC) | state within macrophage |
| Langerhans cell | 2 of 4, both skin | state within DC |
| NKT | 1 of 4, 787 cells | state within T |

13 categories: T, B, plasma, NK_ILC, mast, DC, neutrophil, macrophage, fibroblast, pericyte,
SMC, endothelial, **lymphatic**. TERRA used 11 and lumped lymphatics into endothelial; we do
not, because lymphatics carry the HEV/CCL21 machinery an aggregate needs.

## D32 — `resolution` marks granularity, not doubt, and `unresolved` never gets guessed

**Status:** decided 2026-09-04 · **Prevents** the D30 "0 B cells" error at feature level.

Every row carries `resolution`:

- **fine** — names one state; contributes a state feature.
- **coarse** — names the category only; contributes a count, no state. (skin's `T`, 35,067
  cells, has no subtype.)
- **unresolved** — spans several categories with nothing in the file to divide them; assigned
  to none.

The distinction that matters: a *hybrid name* is still one state and gets one category.
`Fibromyocyte` is a smooth-muscle-derived, fibroblast-like matrix-producing state → SMC.
`Pericyte2_VSMC` is a relatively contractile perivascular/mural state → pericyte. Calling
either "unresolved" was wrong and would have dropped 43,178 cells for no reason.

`unresolved` is for a label whose *granularity* is coarser than the category set: adrenocortical
`Lymphoid` covers T + B + plasma + NK, `Myeloid` covers macrophage + DC + neutrophil + mast,
`Fibroblast/Endothelial` covers three. Assigning `Lymphoid` to T would make ACC's B column NaN
while those B cells sit inside the label — the D30 error rebuilt one layer down.

## D33 — Gate niches on composition; carry the detector as a feature, never as a filter

**Status:** decided 2026-09-04 · **Supersedes** any reading of D28 that gates on detections.

Niches enter on **>= 30 lymphoid cells and >= 2,500 cells**, the lymphoid analogue of TERRA's
macrophage floors. Absolute, comparable across organs, and independent of any caller.

Gating on the detector instead would: delete the skin control (0 lymphoid-rich regions there),
drop ~148 of 184 lymphoid areas in ccRCC, and — because its misses concentrate in sections with
many small patches — preferentially remove the **immature** end of the maturity axis, biasing
that axis toward the answer we are trying to test. It also imports the within-section relative
threshold of D4 into the unit of analysis.

Instead the detector score becomes one column per niche. That turns the recall shortfall into a
question worth asking — *which archetypes can an H&E-only detector see?* — and joins the
archetype catalogue to the H&E-only classifier of decision E rather than leaving them separate.

## D34 — Fractions divide by assignable cells, and every output keeps its label provenance

**Status:** decided 2026-09-04 · **Fixes a bug that reached the core tissues.**

Composition fractions divide by **assignable** cells, not all cells. Cells whose label nobody
could resolve carry no evidence about composition, and leaving them in the denominator deflated
every category by a different amount per tissue: skin `Nonspecific` 9.9%, ccRCC `Unknown` 5.8%,
lung `Proliferation` 0.6%, an adrenocortical-style annotation a third. That is a fake
cross-tissue difference that survives normalisation. The unassignable share is kept as its own
feature, `frac_unassignable`, so a niche made mostly of unlabelled cells clusters apart on that
fact instead of quietly looking lymphoid-poor.

And a result must be readable without the map, which will have moved on:
`archetype_features.py` writes `*_labelmap.tsv` — tissue x source_label x category x
resolution x state x n_cells over the cells actually used. Never reconstruct that from
`CELLTYPE_MAP.tsv` after the fact.

Where the donated word is kept: `source_label` on every joined cell, the `state` half of every
feature name, and `*_labelmap.tsv`. A mapping call is always reversible.

## D35 — The join is on the pair (section, cell_id)

**Status:** decided 2026-09-04 · **Applies to** `cell_tile_join.py`.

Never `cell_id` alone: in the CTCL object `cell_id` repeats 1,856 times across sections, so a
cell-id-only join silently mixes cells from different slides. The pair costs nothing where
`cell_id` happens to be unique.

Section names are the recurring failure, so every run prints the match rate and `--strict`
refuses below `--min-match`. Skin's `xenium_id` matches 33 of 84, and some of its values
concatenate two of our sections with `_`. An unjoined section makes a niche look **empty**
rather than **absent** — the same class of error as D30.

### D35 addendum (2026-09-04) — the `-sNN` suffix is a real section number, so no trim rule

Measured rather than asked, which is the point:

- `CV1-KID-0-FT-1` holds **62,947** cells, `CV1-KID-0-FT-1-s5` holds **87,470**, with
  different coordinates. `CV2-KID-0-FO-1` 31,817 against `-s16` 14,225. Each variant has its
  own directory and its own `spatial_data_processed.h5`.
- Ciro's CTCL object contains **both** `DG33-SKI-0-FFPE-1-s3` and `-s4`, and both `DG36`
  `-s2` and `-s3`, so the annotation distinguishes them too.

So trimming `-sNN` would join one annotation to two genuinely different sections and
double-count it. It also scores worse: ccRCC exact 33, case-insensitive 33, trimmed 32, with
8 colliding groups. **No trim rule.** Case folding stays, because it is a real difference in
capitalisation of the same name and collides with nothing.

Where the names come from, since this was unclear: `sample_name` is the `section_id` array
inside the SIGMMA bank h5 files, read by `build_corpus_sections.bank_sections()` and merged
against the manifest. dj16 built the ccRCC bank; the CTCL and adrenocortical banks were built
here by `extract_ctcl_acc_bank.py`. Neither side of the comparison is a name this project
chose.

The remaining gaps are **coverage, not naming**, and are drafted in
[DATA_REQUESTS.md](DATA_REQUESTS.md): 20 `DG*` sections Ciro annotated that we do not hold,
and 11 `DI*` ccRCC sections likewise.

