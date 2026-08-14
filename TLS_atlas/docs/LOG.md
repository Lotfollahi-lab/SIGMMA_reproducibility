# Working log

Newest first. One entry per working session or Monday review. Keep it short: what moved,
what is blocked, what is being asked of whom. This is the file to read after a week away.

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
