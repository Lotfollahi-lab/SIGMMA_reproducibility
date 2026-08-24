#!/bin/bash
# Assemble per-section TLS AnnData on farm22 CPU. The GPU variants (assemble_tls_array.sh,
# .tiger.sh) target training-normal/s10396, which do not exist on farm22 -- and assembly
# needs no GPU anyway: assemble_tls_anndata.py only reads bank rows and writes h5ad, and
# tls_common imports torch lazily, so nothing here touches a model.
#
# --overwrite is REQUIRED. Without it every task prints "anndata exist, skipping" and the
# run is a no-op: the existing files hold only st_emb_macro because they predate the change
# that writes all six representations.
#
#   cd ~/SIGMMA_reproducibility/TLS_atlas && bsub < assemble_tls_array.cpu.sh
#
# Array range: --idx is a 1-based POSITIONAL index into corpus_sections.csv, so [1-184]
# covers the first 184 rows only. That matches the cancer-only corpus; if the csv now holds
# every tissue, sections beyond 184 are never assembled. Check with:
#   python -c "import tls_common as tc; d=tc.load_corpus(); print(len(d)); print(d.tissue.value_counts())"
# and widen the range if you want SCOPE="all" to be complete.
#
# Memory: read_spatial() loads one section's full sparse X. 32 GB is a guess with headroom.
# MEASURE IT and shrink: module load cellgen/job-query && job-query --id <jobid> --json
#
#BSUB -J assemble_tls[1-184]
#BSUB -q normal
#BSUB -n 2
#BSUB -M 32000
#BSUB -R "select[mem>32000] rusage[mem=32000] span[hosts=1]"
#BSUB -o /lustre/scratch126/cellgen/lotfollahi/ss69/TLS/logs/assemble_tls.%J.%I.out
#BSUB -e /lustre/scratch126/cellgen/lotfollahi/ss69/TLS/logs/assemble_tls.%J.%I.err
#BSUB -G team361

set -euo pipefail
export OMP_NUM_THREADS=${LSB_DJOB_NUMPROC:-2}

source /nfs/team361/zh4/Environments/sigmma2/bin/activate
# Run from wherever the job was submitted, so this works from any checkout.
cd "${LS_SUBCWD:-$PWD}"
python assemble_tls_anndata.py --idx "$LSB_JOBINDEX" --overwrite
