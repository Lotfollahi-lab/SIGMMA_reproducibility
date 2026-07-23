#!/bin/bash
#BSUB -J detect_tls[1-184]
#BSUB -q training-normal
#BSUB -U lotfollahi-training-normal
#BSUB -gpu "mode=shared:num=1:gmem=4000"
#BSUB -n 4
#BSUB -M 32000
#BSUB -R "select[mem>32000] rusage[mem=32000] span[hosts=1]"
#BSUB -o /lustre/scratch126/cellgen/lotfollahi/zh4/SIGMMA/TLS/logs/detect_tls.%J.%I.out
#BSUB -e /lustre/scratch126/cellgen/lotfollahi/zh4/SIGMMA/TLS/logs/detect_tls.%J.%I.err
#BSUB -G s10396

# ST-signature TLS detection (CPU; no container/prep needed). For optional HookNet
# germinal-center corroboration (has_gc), first run prep_wsi_array + a HookNet pass,
# then re-run this with --overwrite.
source /nfs/team361/zh4/Environments/sigmma2/bin/activate
cd /nfs/users/nfs_z/zh4/Important/Zichen_codebase/SIGMMA/TLS_Integrated/scripts
python detect_tls_section.py --idx $LSB_JOBINDEX
