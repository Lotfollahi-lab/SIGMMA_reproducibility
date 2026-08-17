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
