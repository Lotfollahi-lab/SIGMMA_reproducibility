#!/bin/bash
#BSUB -J grade_tls[1-184]
#BSUB -q normal
#BSUB -n 2
#BSUB -M 32000
#BSUB -R "select[mem>32000] rusage[mem=32000] span[hosts=1]"
#BSUB -o /lustre/scratch126/cellgen/lotfollahi/zh4/SIGMMA/TLS/logs/grade_tls.%J.%I.out
#BSUB -e /lustre/scratch126/cellgen/lotfollahi/zh4/SIGMMA/TLS/logs/grade_tls.%J.%I.err
#BSUB -G team361

# Per-TLS marker stats for the transcriptomic (ST) maturation grader. CPU only --
# no GPU and no H&E, unlike subtype_tls_array.sh. Memory matches detect_tls_array.sh
# because it re-reads the same spatial h5 and re-runs the same detection; check the
# real usage with job-query before trusting 32G as right-sized.
#
# The flags below MUST match the detection run or membership will not line up and
# the job aborts (by design). Afterwards, run once on the head node or a short job:
#   python grade_tls_corpus.py --rule kmeans                 # atlas-faithful
#   python grade_tls_corpus.py --rule kmeans --fit-scope tissue
#   python grade_tls_corpus.py --rule absolute --min-frac 0.05   # D4 alternative

source /nfs/team361/zh4/Environments/sigmma2/bin/activate
# Run from wherever the job was submitted, so this works from any checkout.
# LSF sets LS_SUBCWD to the submission directory; $PWD is the fallback if run directly.
cd "${LS_SUBCWD:-$PWD}"
python grade_tls_section.py --idx $LSB_JOBINDEX
