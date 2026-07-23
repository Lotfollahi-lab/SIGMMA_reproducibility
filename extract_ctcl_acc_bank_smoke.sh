#!/bin/bash
#BSUB -J ctcl_acc_smoke
#BSUB -q training-normal
#BSUB -gpu "mode=exclusive_process:num=1:gmem=80000"
#BSUB -n 8
#BSUB -M 80000
#BSUB -R "select[mem>80000] rusage[mem=80000] span[hosts=1]"
#BSUB -G s10396
#BSUB -o /lustre/scratch126/cellgen/lotfollahi/zh4/SIGMMA/logs/ctcl_acc_smoke.%J.out
#BSUB -e /lustre/scratch126/cellgen/lotfollahi/zh4/SIGMMA/logs/ctcl_acc_smoke.%J.err

source /nfs/team361/zh4/Environments/sigmma2/bin/activate
export PYTHONPATH=/nfs/team361/dj16/projects/SIGMMA

python /nfs/users/nfs_z/zh4/Important/Zichen_codebase/SIGMMA/TLS_Integrated/scripts/extract_ctcl_acc_bank.py \
    --config /nfs/users/nfs_z/zh4/Important/Zichen_codebase/SIGMMA/TLS_Integrated/configs/ctcl_acc_retrieval_sigmma.yaml \
    --tissue all \
    --split all \
    --max_slides 1 \
    --out_dir /lustre/scratch126/cellgen/lotfollahi/zh4/SIGMMA/TLS/bank_smoke \
    --batch_size 128 \
    --num_workers 8
