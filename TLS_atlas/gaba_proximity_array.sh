#!/bin/bash
#BSUB -J gaba_prox[1-184]
#BSUB -q normal
#BSUB -n 2
#BSUB -M 32000
#BSUB -R "select[mem>32000] rusage[mem=32000] span[hosts=1]"
#BSUB -o /lustre/scratch126/cellgen/lotfollahi/zh4/SIGMMA/TLS/logs/gaba_prox.%J.%I.out
#BSUB -e /lustre/scratch126/cellgen/lotfollahi/zh4/SIGMMA/TLS/logs/gaba_prox.%J.%I.err
#BSUB -G team361

# Per-TLS GABA-neighbourhood covariates. CPU only — no GPU, no container.
# The script self-skips any section that is not renal_cell_carcinoma, so the array can
# span the whole corpus; non-RCC indices exit in seconds.
#
# Requires detect_tls_section.py to have run (and ideally subtype_tls_section.py, whose
# E/P/S calls are joined when present).
source /nfs/team361/zh4/Environments/sigmma2/bin/activate
cd /nfs/users/nfs_z/zh4/Important/Zichen_codebase/SIGMMA/TLS_Integrated/scripts
python gaba_proximity_section.py --idx $LSB_JOBINDEX

# Then aggregate and run the test:
#   python gaba_proximity_summary.py
