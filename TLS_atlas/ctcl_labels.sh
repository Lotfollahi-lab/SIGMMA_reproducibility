#!/bin/bash
#BSUB -J ctcl_labels
#BSUB -q normal
#BSUB -G team361
#BSUB -n 2
#BSUB -M 64000
#BSUB -R "select[mem>64000] rusage[mem=64000] span[hosts=1]"
#BSUB -o logs/ctcl_labels.%J.out
#BSUB -e logs/ctcl_labels.%J.err

source /nfs/team361/zh4/Environments/sigmma2/bin/activate
cd ~/SIGMMA_reproducibility/TLS_atlas
python ctcl_labels.py
