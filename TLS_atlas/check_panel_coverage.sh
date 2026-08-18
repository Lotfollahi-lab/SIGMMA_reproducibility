#!/bin/bash
#BSUB -J panel_cov
#BSUB -q normal
#BSUB -n 1
#BSUB -M 4000
#BSUB -R "select[mem>4000] rusage[mem=4000]"
#BSUB -o /lustre/scratch126/cellgen/lotfollahi/zh4/SIGMMA/TLS/logs/panel_cov.%J.out
#BSUB -e /lustre/scratch126/cellgen/lotfollahi/zh4/SIGMMA/TLS/logs/panel_cov.%J.err
#BSUB -G team361

# Which sections have all four grading markers, and how big is the biggest one.
# Reads only gene names and array shapes -- no expression -- so 4G is ample and it
# runs in minutes. Run this BEFORE grade_tls_array.sh.

source /nfs/team361/zh4/Environments/sigmma2/bin/activate
# Run from wherever the job was submitted, so this works from any checkout.
# LSF sets LS_SUBCWD to the submission directory; $PWD is the fallback if run directly.
cd "${LS_SUBCWD:-$PWD}"
python check_panel_coverage.py
