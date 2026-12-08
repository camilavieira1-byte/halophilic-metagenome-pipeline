#!/bin/bash
#SBATCH --job-name=mergetrim
#SBATCH --output=logs/mergetrim_%j.out
#SBATCH --error=logs/mergetrim_%j.err
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --partition=batch
#SBATCH --account=YOUR_SLURM_ACCOUNT

source activate phabox_env
cd ${SALINE_BASE}

python mergetrim.py
