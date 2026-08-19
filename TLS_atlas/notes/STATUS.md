# Status — updated 2026-08-19

## Where I am
The gene-based maturation grader is **written, run, and has produced findings**. 998 TLS
measured, 624 gradeable; 374 excluded because 37 sections carry a 253–470-gene panel that
lacks the markers (16 CTCL, 10 GBM, 11 HEST) — that exclusion cost 37% of the TLS, far more
than the zero-vs-not-assayed problem it was built to avoid.

- **Step 1 (E-TLS vs mature) is sound.** Early q95 CR2 0.004 / FCER2 0.000 against mature
  0.328 / 0.764, silhouette 0.931. The absolute rule (70 FDC+) and k-means (67) agree, which
  settles D4 for step 1.
- **Step 2 (P vs S) is invalid — D20.** BCL6 runs *backwards*: higher in P (0.173) than S
  (0.149). MKI67 supplies the entire separation, so step 2 is a proliferation detector, not a
  germinal-centre detector. Independently underpowered anyway: E 557 / P 53 / S 14.
- **The two graders disagree — D21.** kappa 0.257 overall, 0.305 for E-vs-mature. 67 mature by
  genes, 96 by YOLO, only 32 by both. Gene grade is primary; YOLO retained as comparator.

Q1 still stands from 08-17: ST embedding 0.937, H&E 0.533, joint 0.905, density 0.493
(D16/D17, provisional).

## Next step
`grade_tls_corpus.py --stat frac_pos` — does D20's BCL6 inversion survive a statistic that is
sensitive to rare cells, or is it a q95 sparsity artefact? The `--stat` flag was added in
3e8ebf7 for exactly this and has not been run. Cheap: the corpus job used 159 MB.

## Open questions
- **D20 — is step 2 rescuable?** `--stat frac_pos` answers it. If BCL6 still inverts, the
  atlas's step 2 does not transfer to Xenium panels and should be replaced, not tuned.
- **Is the H&E modality usable in this corpus at all?** Three independent signals now:
  HookNet failed (2026-07), `image_emb_macro` at chance (D16), and the YOLO grader disagrees
  with the gene grader (D21). dj16 and Carlo should hear this.
- Is `image_emb_macro` degenerate or merely uninformative? Per-dimension variance and norms on
  ~3,000 bank rows — one command, still not run.
- **D1** — 8 tissues or 14? Data argues for 14. Awaiting Carlo.
- **D18/D19** provisional until reviewed against the run that has now happened.
- Does maturity concentrate in one tissue? The per-tissue `grade_st` crosstab is unwritten.
- What is `CV4-KID-0-FT-1-s3`? 65.8% lymphoid across 149 tiles — possibly a lymph node.
- Skin section-ID join: ccRCC was 98.2%, the skin half of `check_join` is still unread.

## Blocked on
- **Lloyd Steele** — which of the 77 label columns in the skin object is final. Unguessable.
- **Danyial / dj17** — where the ccRCC patient IDs live (`donor` is a file path, so D5's
  patient grouping is impossible for RCC).
- **liver** (zh4 / Jonas, ownership unresolved) and **lung** (no owner). Together 1,748 of
  3,432 regions and the two most TLS-likely tissues.

## Housekeeping
- Grader tasks peaked at **213 MB against 12 GB requested** (~50× over); corpus job 159 MB of
  8 GB. Right-size both before any repeat run.
- `grade_tls_corpus.py` emits pandas FutureWarnings (concat with all-NA columns, fillna
  downcasting) — cosmetic now, will break on a pandas bump.
