#!/bin/bash
#BSUB -J assemble_tls[1-184]
#BSUB -q training-normal
#BSUB -U lotfollahi-training-normal
#BSUB -gpu "mode=shared:num=1:gmem=4000"
#BSUB -n 4
#BSUB -M 48000
#BSUB -R "select[mem>48000] rusage[mem=48000] span[hosts=1]"
#BSUB -o /lustre/scratch126/cellgen/lotfollahi/zh4/SIGMMA/TLS/logs/assemble_tls.%J.%I.out
#BSUB -e /lustre/scratch126/cellgen/lotfollahi/zh4/SIGMMA/TLS/logs/assemble_tls.%J.%I.err
#BSUB -G s10396

source /nfs/team361/zh4/Environments/sigmma2/bin/activate
cd /nfs/users/nfs_z/zh4/Important/Zichen_codebase/SIGMMA/TLS_Integrated/scripts
python assemble_tls_anndata.py --idx $LSB_JOBINDEX
