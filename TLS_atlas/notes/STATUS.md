# Status — updated 2026-08-21

## Where I am
The group meeting fixed the pipeline shape and the headline deliverable. Detection is
validated two ways out of three: the **score** against expert composition (AUROC 0.771,
`lymphoid` + `mean`), and **by eye** on the MintFlow TLS section, where our detector recovers
the same region and it is visible in the H&E. The third leg — do the detected **regions** land
on expert-annotated lymphoid areas — now has a script (`validate_detections.py`) and one run
on `CV1-KID-0-FT-2` whose results are still on the farm.

- **Plan:** `docs/PLAN.md`, decisions A–H, provisional until promoted to `docs/DECISIONS.md`.
- **Notebook:** `pipeline_A_all_stages.ipynb`, all five stages, never yet executed.
- **Q1 numbers are the wrong statistic.** All nine reports and the PDF predate `a94f505`
  (pooled AUROC), so 0.937 / 0.533 / 0.905 are 4-fold unweighted means. Re-run needed before
  any of them is quoted again.
- **The 3,432 regions used `--score score_genes`** (AUROC 0.565), not the `mean` D19 resolved
  to (0.771). The default was never changed. Do not treat them as final.

## Next step
Pull the validation output to the laptop and read it: does precision clear the random-placement
null, and did the membership check pass? Both paths are in `docs/RUNBOOK.md`.

## Open questions
- **Does the detector land on the expert areas?** One section run, unread. That number decides
  whether stage 4/5 work is worth building on.
- **Re-detect with `--score mean`?** It changes every region and invalidates the graders unless
  they are re-run with the same flag. Cheap to do, disruptive to sequence.
- **D20 — is step 2 rescuable?** `--stat frac_pos` still not run; the flag was added in
  `3e8ebf7` for exactly this.
- **D1** — 8 tissues or 14? Data argues 14. Awaiting Carlo.
- **Is the H&E modality usable?** D24 says yes non-linearly (0.760 boosted), superseding D16 —
  but that figure is also a fold mean, so it moves when Q1 is re-run.
- What is `CV4-KID-0-FT-1-s3`? 65.8% lymphoid across 149 tiles, possibly a lymph node.

## Blocked on
- **dj17 / Danyial** — where ccRCC patient IDs live. Until then `q1_separability.py` groups by
  section only, so it leaks across sections of one patient and decision B cannot be met.
- **Lloyd Steele** — which of the 77 skin label columns is final.
- **liver** (ownership unresolved) and **lung** (no owner): 1,748 of 3,432 regions.

## Housekeeping
- `notes/` is **tracked**, not gitignored — the claim inside `notes/DECISIONS.md` is stale, and
  the meeting note with names will publish on the next push. Decide before pushing.
- Grader tasks peaked at 213 MB against 12 GB requested (~50× over). Right-size before repeats.
