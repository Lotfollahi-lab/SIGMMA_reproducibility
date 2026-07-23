#!/bin/bash
#BSUB -J subtype_tls[1-184]
#BSUB -q training-normal
#BSUB -U lotfollahi-training-normal
#BSUB -gpu "mode=shared:num=1:gmem=8000"
#BSUB -n 4
#BSUB -M 24000
#BSUB -R "select[mem>24000] rusage[mem=24000] span[hosts=1]"
#BSUB -o /lustre/scratch126/cellgen/lotfollahi/zh4/SIGMMA/TLS/logs/subtype_tls.%J.%I.out
#BSUB -e /lustre/scratch126/cellgen/lotfollahi/zh4/SIGMMA/TLS/logs/subtype_tls.%J.%I.err
#BSUB -G s10396

source /nfs/team361/zh4/Environments/tls_yolo/bin/activate
cd /nfs/users/nfs_z/zh4/Important/Zichen_codebase/SIGMMA/TLS_Integrated/scripts
python subtype_tls_section.py --idx $LSB_JOBINDEX
