# Status — updated 2026-08-18

## Where I am
Q1 stands from 2026-08-17: **SIGMMA's ST embedding separates lymphoid-aggregate tiles well
(AUROC 0.937, leave-one-section-out), beats MintFlow's 10-gene panel (0.781), and is not a
density artefact (0.493).** The H&E embedding is at chance (0.533) and the joint arm (0.905)
is worse than ST alone — D16/D17, both provisional.

Today: read the pan-cancer TLS atlas paper (Cho et al., *Science* 2026) and found we had been
using only **one of its two maturation graders** — the H&E/YOLO one, i.e. the modality D16
shows is at chance in this corpus. Wrote the missing gene-based grader:
`grade_tls_section.py` (per section, measures 4 markers per TLS) + `grade_tls_corpus.py`
(pools, fits, calls E/P/S, prints the crosstab against the YOLO grades) + `grade_tls_array.sh`.
Existing scripts untouched. **Neither new script has been run** — no scientific Python locally,
paths are farm-side.

Also confirmed our detection signature is the atlas's, gene for gene (17-gene `lymphoid`), and
found one arithmetic divergence: they take a plain mean, we use `sc.tl.score_genes`.

## Next step
Submit `grade_tls_array.sh` (184 tasks, CPU, no GPU), then run `grade_tls_corpus.py --rule
kmeans` and `--rule absolute` and read the ST-vs-YOLO agreement it prints.

## Open questions
- **D18/D19 recorded, both provisional** — gene grade is now the primary maturity call
  (D18); `score_genes` kept but made reversible via `--score mean` (D19). Both need the
  first real run before they can be marked decided.
- **Is the H&E modality usable in this corpus at all?** Two independent failures now
  (HookNet 2026-07, `image_emb_macro` at chance). If it holds, dj16 and Carlo should hear it.
- Is `image_emb_macro` degenerate or merely uninformative? Per-dimension variance and vector
  norms on ~3,000 bank rows — one command, still not run. Then rerun image-only with
  `--max-sections 30`.
- **D1** — 8 tissues or 14? Data argues for 14. Awaiting Carlo.
- **D4** — absolute composition rule vs relative threshold. `--rule absolute` now makes this
  directly testable rather than theoretical.
- What is `CV4-KID-0-FT-1-s3`? 65.8% lymphoid across only 149 tiles — possibly a lymph node.
- Does the skin section-ID join work? ccRCC was 98.2%; the skin half of `check_join` is unread.

## Blocked on
- **Lloyd Steele** — which of the 77 label columns in the skin object is final. Unguessable.
- **Danyial / dj17** — where the ccRCC patient IDs live (`donor` is a file path, so D5's
  patient grouping is impossible for RCC as things stand).
- **liver** (zh4 / Jonas — ownership unresolved) and **lung** (no owner at all). Together
  1,748 of 3,432 regions and the two most TLS-likely tissues.
