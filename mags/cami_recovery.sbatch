#!/bin/bash
# Where each CAMI 3 genome ends up in the pooled graph run: see cami_recovery.py.
#SBATCH --account=def-rec3141
#SBATCH --time=3:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=200G
#SBATCH --output=/project/6043541/rec3141/sniffer/logs/cami_recovery.log
set -e
module load StdEnv/2023 python/3.11 scipy-stack; mkdir $SLURM_TMPDIR/g; tar xzf /project/6043541/rec3141/sniffer/cami3/ref/source_genomes.tar.gz -C $SLURM_TMPDIR/g --no-same-owner
python /project/6043541/rec3141/sniffer/ry/cami_recovery.py
