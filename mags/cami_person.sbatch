#!/bin/bash
# One person (two visits) of the CAMI 3 toy data per task: graph binning + refine.
#SBATCH --account=def-rec3141
#SBATCH --array=0-9
#SBATCH --time=8:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=48
#SBATCH --mem=180G
#SBATCH --output=/project/6043541/rec3141/sniffer/logs/cami_person_%a.log
set -eo pipefail
P=/project/6043541/rec3141/sniffer; C=$P/cami3; module load StdEnv/2023 python/3.11 scipy-stack; . $P/ry/env/bin/activate
V=(0,1 2,7 3,5 4,8 6,19 9,12 10,15 11,13 14,16 17,18); p=$SLURM_ARRAY_TASK_ID; D=$C/person/p$p; mkdir -p $D/reads
for s in ${V[$p]//,/ }; do ln -sf $C/reads/s${s}_1.fq.gz $C/reads/s${s}_2.fq.gz $D/reads/; done
bash $P/ry/ry_all.sh $D/reads $D/ry new=150
for k in before after; do mkdir -p $C/person/all_$k; for f in $D/ry/refined/$k/*.fa; do ln -sf $f $C/person/all_$k/p${p}_$(basename $f); done; done
