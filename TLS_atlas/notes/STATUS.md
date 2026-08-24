# Status — updated 2026-08-24

## Where I am
The A-path pipeline runs end to end and produced its first real result, which is a **negative
one about the detector rather than about biology** (D27).

- **The detector calls ~42% of a slide.** On `NCBI783`: core 11.6%, rim 30.6%, ring 22.9%,
  background 34.8%. Regions are median 6 tiles, max 257 (~4.2 mm²). These are not 100–500 µm
  structures, and D15's "1–4 tiles" assumption is wrong for this corpus.
- **Aggregates cluster by organ in all nine representations**, both energy and mean: 0.105–0.196
  different-tissue neighbours against a null of 0.755, z −83 to −188. Not a size or coherence
  artefact. But uninterpretable while a region is half a slide.
- **Two stable orderings worth keeping:** energy beats mean in all nine (set comparison sees
  something the mean loses); H&E crosses tissue most and joint least, so morphology is the least
  organ-bound modality.
- **Detection validated on two legs of three** (D26): score vs expert composition AUROC 0.771,
  and by eye on the MintFlow TLS section. The regions-vs-annotation leg has a script
  (`validate_detections.py`) whose first run is still unread.

## Next step
Run stage 5c: compare `aggregate − its own ring` instead of absolute position. Written and
committed (`4fbcebe`), never executed. It is the cheapest test of whether the organ clustering
is tissue context or the aggregates themselves.

## Open questions
- **Does the contrast free the cross-organ signal?** Stage 5c answers it. If contrast is still
  far below the null, that is a real negative result and worth reporting as one.
- **Re-detection design.** Mask + `--score mean` + p-value against a rotation null + an absolute
  B/T floor, in one pass. Store `p_value`/`mass`/`n_B_cells`/`n_T_cells` as columns so changing
  the cutoff never needs another corpus run. The null must rotate the smoothed score map inside
  the tissue mask, not shuffle cells freely.
- **D1** — 8 tissues or 14? Data argues 14; still awaiting Carlo.
- **D20** — is grader step 2 rescuable? `--stat frac_pos` added in `3e8ebf7`, still not run.
- Q1's published numbers are all pre-`a94f505` fold means; `q1_scales.sh` re-run not done.

## Blocked on
- **dj17 / Danyial** — ccRCC patient IDs. Under cancer scope `patient_id` coverage is **0%**
  (liver at 89% is the only source and cancer scope drops it), so decision B cannot be met.
- **Lloyd Steele** — which of the 77 skin label columns is final.
- **liver** (ownership unresolved) and **lung** (no owner): 1,748 of 3,432 regions.

## Housekeeping
- `notes/` is **tracked**. `notes/meetings/2026-08-21-sigmma-group.md` is still uncommitted and
  contains names and candid lines; committing publishes it to the lab GitHub.
- JupyterLab autosaves notebooks, so `git stash` before `git pull` loops forever. Kill the
  Jupyter job first, or set up an output-stripping filter.
- Assembler now has a farm22 CPU variant (`assemble_tls_array.cpu.sh`) with `--overwrite`; the
  GPU variant lacked the flag and was a silent no-op. Memory request 32 GB is an unmeasured guess.
