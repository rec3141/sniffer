#!/bin/bash
#SBATCH --account=def-rec3141
#SBATCH --time=3:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=240G
#SBATCH --output=/project/6043541/rec3141/sniffer/logs/strain_sharing.log
P=/project/6043541/rec3141/sniffer; module load StdEnv/2023 python/3.11 scipy-stack; python $P/ry/strain_sharing.py $P/megahit $P/strain_sharing
