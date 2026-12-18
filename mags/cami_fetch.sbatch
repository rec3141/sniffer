#!/bin/bash
# Split one downloaded CAMI 3 toy sample (see cami_get.sh) into read pairs.
#SBATCH --account=def-rec3141
#SBATCH --array=0-19
#SBATCH --time=2:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --output=/project/6043541/rec3141/sniffer/logs/cami_split_%a.log
set -euo pipefail
O=/project/6043541/rec3141/sniffer/cami3; N=$SLURM_ARRAY_TASK_ID; mkdir -p $O/reads; cd $SLURM_TMPDIR; [ -s $O/reads/s${N}_2.fq.gz ] && exit
# Reads are interleaved pairs named @SxRy/1 and @SxRy/2; any pair out of step fails the task.
tar xzf $O/tar/sample_${N}_reads.tar.gz -O --wildcards '*anonymous_reads.fq.gz' | gzip -dc | awk 'NR%8==1{a=$1; sub(/\/1$/,"",a)} NR%8==5{b=$1; sub(/\/2$/,"",b); if(a!=b){print "pair mismatch",a,b > "/dev/stderr"; exit 1}} {if((NR-1)%8<4) print | "gzip -1 > r1.gz"; else print | "gzip -1 > r2.gz"} END{if(NR%8) exit 1; print NR/8 " pairs" > "/dev/stderr"}'
gzip -t r1.gz r2.gz; cp r1.gz $O/reads/s${N}_1.fq.gz; cp r2.gz $O/reads/s${N}_2.part; mv $O/reads/s${N}_2.part $O/reads/s${N}_2.fq.gz
