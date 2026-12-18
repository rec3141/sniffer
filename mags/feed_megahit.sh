#!/bin/bash -l
#SBATCH --account=def-rec3141
#SBATCH --job-name=sniffer-feed
#SBATCH --time=00:20:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --output=logs/mh/%x-%j.out
# Submit megahit_all.sbatch for every sample whose two files have their full expected size and
# that has not been submitted before, then queue itself again in 2 h until all are submitted.
# Usage: feed_megahit.sh [ROUNDS_LEFT] [extra sbatch args, e.g. --dependency=afterok:ID]
set -euo pipefail
B=/project/6043541/rec3141/sniffer; cd $B; mkdir -p megahit logs/mh; touch megahit/submitted
export PATH=$PATH:/opt/software/slurm/bin; LEFT=${1:-60}; shift || true
FQ=/project/6043541/rec3141/prjna449784/fastq
IDX=$(awk -F'\t' 'FILENAME==ARGV[1]{d[$1];next} FNR>1&&!(FNR in d){split($3,b,";"); print FNR,$1,b[1],b[2]}' megahit/submitted src/PRJNA449784_md5.tsv | while read -r i r b1 b2; do
  [ "$(stat -c %s $FQ/${r}_1.fastq.gz 2>/dev/null)" = "$b1" ] && [ "$(stat -c %s $FQ/${r}_2.fastq.gz 2>/dev/null)" = "$b2" ] && echo $i || true; done)
if [ -n "$IDX" ]; then
  J=$(sbatch --parsable --array=$(echo $IDX | tr ' ' ',')%50 "$@" megahit_all.sbatch)
  for i in $IDX; do printf '%s\t%s\n' $i $J; done >> megahit/submitted; echo "submitted $(echo $IDX | wc -w) samples as $J"
fi
REST=$(( $(wc -l < src/PRJNA449784_md5.tsv) - 1 - $(wc -l < megahit/submitted) )); echo "$REST samples still to come, $LEFT rounds left"
if [ $REST -gt 0 ] && [ $LEFT -gt 0 ]; then sbatch --parsable --begin=now+2hours feed_megahit.sh $((LEFT-1)); fi
