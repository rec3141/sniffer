#!/bin/bash
# One CAMI 3 toy sample per task, as in a study with one sample per person: graph binning + refine.
#SBATCH --account=def-rec3141
#SBATCH --array=0-19
#SBATCH --time=8:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=48
#SBATCH --mem=180G
#SBATCH --output=/project/6043541/rec3141/sniffer/logs/cami_single_%a.log
set -eo pipefail
P=/project/6043541/rec3141/sniffer; C=$P/cami3; module load StdEnv/2023 python/3.11 scipy-stack; . $P/ry/env/bin/activate
s=$SLURM_ARRAY_TASK_ID; D=$C/single/s$s; mkdir -p $D/reads
ln -sf $C/reads/s${s}_1.fq.gz $C/reads/s${s}_2.fq.gz $D/reads/
bash $P/ry/ry_all.sh $D/reads $D/ry new=150
# v1 and v2 hold the first and second visit of each person.
case $s in 0|2|3|4|6|9|10|11|14|17) v=v1;; *) v=v2;; esac
A=$C/single/$v; mkdir -p $A; for f in $D/ry/refined/after/*.fa; do ln -sf $f $A/s${s}_$(basename $f); done
