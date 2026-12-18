#!/bin/bash
# Pooled graph binning of all 20 CAMI 3 toy samples.
#SBATCH --account=def-rec3141
#SBATCH --time=1-00:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=192
#SBATCH --mem=740G
#SBATCH --output=/project/6043541/rec3141/sniffer/logs/cami_ry.log
set -eo pipefail
P=/project/6043541/rec3141/sniffer; module load StdEnv/2023 python/3.11 scipy-stack; . $P/ry/env/bin/activate
[ $(ls $P/cami3/reads/*_2.fq.gz | wc -l) = 20 ] || { echo "samples missing"; exit 1; }
bash $P/ry/ry_all.sh $P/cami3/reads $P/cami3/ry new=150
