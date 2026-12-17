#!/bin/bash -l
#SBATCH --job-name=sniffer-eic
#SBATCH --time=00:45:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --output=%x-%j.out
# Submit from the output directory: sbatch extract_eics.sbatch STUDY_DIR
set -euo pipefail
module load StdEnv/2023 python/3.11 scipy-stack
python "$SLURM_SUBMIT_DIR/extract_eics.py" "$1" "$SLURM_SUBMIT_DIR/eics.npz"
