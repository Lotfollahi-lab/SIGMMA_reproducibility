#!/bin/bash
# Corpus audit — CPU only, no GPU. Answers D2/D7/D8 + Figure 1 numbers.
#
# Resource reasoning (replace placeholders marked PLACEHOLDER before first run):
#   -n 1      audit_corpus.py is single-threaded (pandas/h5py, no parallel section)
#   -M 8000   MEASURE ME. Holds ~350 gene-name sets (~500 strings each) + small
#             parquet concat; 8 GB is generous, but the first run is the measurement.
#   -q normal 12 h limit; expected runtime is minutes, dominated by opening ~350
#             h5 files on lustre.
#   no -gpu   nothing here touches torch.
#BSUB -J tls_audit
#BSUB -q normal
#BSUB -n 1
#BSUB -M 8000
#BSUB -R "select[mem>8000] rusage[mem=8000] span[hosts=1]"
#BSUB -o logs/tls_audit.%J.out
#BSUB -e logs/tls_audit.%J.err
# farm22 rejects the sXXXX cost-code groups (they are for the GPU clusters only):
# use team361 here, s10396 on cub22/tiger22.
#BSUB -G team361

set -euo pipefail
export OMP_NUM_THREADS=1

source /nfs/team361/zh4/Environments/sigmma2/bin/activate
# Run from wherever the job was submitted, so this works from any checkout.
# LSF sets LS_SUBCWD to the submission directory; $PWD is the fallback if run directly.
cd "${LS_SUBCWD:-$PWD}"
python audit_corpus.py --all-tissues --out /lustre/scratch126/cellgen/lotfollahi/ss69/TLS/audit_report.md
