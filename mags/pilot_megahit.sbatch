#!/bin/bash -l
#SBATCH --account=def-rec3141
#SBATCH --job-name=sniffer-megahit
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=120G
#SBATCH --output=logs/%x-%j.out
# Yardstick only: MEGAHIT on the pilot's clean reads. Usage: sbatch pilot_megahit.sbatch SAMPLE
set -euo pipefail
module load StdEnv/2023 apptainer
B=$SLURM_SUBMIT_DIR; O=$B/pilot/$1; T=$SLURM_TMPDIR
SIF=/project/6043541/GENICE/danaSeq/illumina_assembly/.danaseq-illumina-assembly.sif
M=$(apptainer exec $SIF sh -c 'ls /opt/conda/envs/*megahit*/bin/megahit /opt/conda/envs/*/bin/megahit 2>/dev/null | head -1'); echo "megahit $M"
/usr/bin/time -f "## megahit: %e s wall, %M KB peak" apptainer exec -B $B,$T --env PATH=$(dirname $M):/usr/bin:/bin $SIF $M -1 $O/clean_1.fq.gz -2 $O/clean_2.fq.gz -t 32 --min-contig-len 1000 -o $T/mh 2>&1 | tail -15
cp $T/mh/final.contigs.fa $O/megahit.fa
for f in $O/dbg.fa $O/megahit.fa; do [ -s $f ] && awk '/^>/{if(l)print l;l=0;next}{l+=length}END{print l}' $f | sort -nr | awk -v f=$(basename $f) '{a[NR]=$1;s+=$1;if($1>=10000)t+=$1}END{for(i=1;i<=NR;i++){c+=a[i];if(c>=s/2){print f,"contigs",NR,"bp",s,"N50",a[i],"max",a[1],"bp in >=10kb",t;exit}}}'; done
