#!/bin/bash
#BSUB -J q2_maturity
#BSUB -q normal
#BSUB -n 2
#BSUB -M 16000
#BSUB -R "select[mem>16000] rusage[mem=16000] span[hosts=1]"
#BSUB -o /lustre/scratch126/cellgen/lotfollahi/ss69/TLS/logs/q2_maturity.%J.out
#BSUB -e /lustre/scratch126/cellgen/lotfollahi/ss69/TLS/logs/q2_maturity.%J.err
#BSUB -G team361

# Q2: does the SIGMMA embedding separate mature from early aggregates? Binary only
# (D20 killed the P-vs-S arm). Needs assemble_tls_array.sh to have run with the
# six-representation version, and a grades parquet from grade_tls_corpus.py.

source /nfs/team361/zh4/Environments/sigmma2/bin/activate
# Run from wherever the job was submitted, so this works from any checkout.
# LSF sets LS_SUBCWD to the submission directory; $PWD is the fallback if run directly.
cd "${LS_SUBCWD:-$PWD}"
python q2_maturity.py \
    --grades grades_st_kmeans_cr2-fcer2_bcl6-mki67.parquet \
    --out reports/q2_maturity.md
python q2_maturity.py \
    --grades grades_st_kmeans_cr2-fcer2_bcl6-mki67.parquet \
    --within-tissue --out reports/q2_maturity_per_tissue.md
