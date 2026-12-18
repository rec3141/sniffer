#!/bin/bash -l
#SBATCH --account=def-rec3141
#SBATCH --job-name=sniffer-mh
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=100G
#SBATCH --output=logs/mh/%x-%A_%a.out
# Verify, clean and MEGAHIT-assemble one sample. The array index is the sample's line in the MD5
# table; use feed_megahit.sh to submit. Keeps contigs (>= 500 bp), cleaning
# stats, and every final-k unitig of any length: `megahit_toolkit contig2fastg 141` turns those into
# the assembly graph.
set -euo pipefail
module load StdEnv/2023 apptainer
B=/project/6043541/rec3141/sniffer; T=$SLURM_TMPDIR; N=$SLURM_CPUS_PER_TASK; O=$B/megahit
FQ=/project/6043541/rec3141/prjna449784/fastq
SIF=/project/6043541/GENICE/danaSeq/illumina_assembly/.danaseq-illumina-assembly.sif
IFS=$'\t' read -r R S _ MD < <(sed -n "${SLURM_ARRAY_TASK_ID}p" $B/src/PRJNA449784_md5.tsv)
echo "$R $S $(hostname)"; [ ! -s $O/$S.fa.gz ] || { echo "already done"; exit 0; }
A="apptainer exec -B $B,$T,$FQ $B/danaseq-rust.sif"
tm() { /usr/bin/time -f "## $1: %e s wall, %M KB peak" "${@:2}"; }
printf '%s  %s\n' ${MD%;*} $FQ/${R}_1.fastq.gz ${MD#*;} $FQ/${R}_2.fastq.gz > $T/md5; md5sum -c $T/md5
tm fastprep $A fastprep-rs -1 $FQ/${R}_1.fastq.gz -2 $FQ/${R}_2.fastq.gz --out1 $T/q1.fq.gz --out2 $T/q2.fq.gz --qc-json $T/fastprep.json --threads $N 2>&1 | tail -2
tm dehost $A bbmap-rs dehost --ref $B/db/hg19_masked.bbidx --in1 $T/q1.fq.gz --in2 $T/q2.fq.gz --outu1 $T/c1.fq.gz --outu2 $T/c2.fq.gz --threads $N 2>&1 | tail -2
rm $T/q1.fq.gz $T/q2.fq.gz
M=$(apptainer exec $SIF sh -c 'ls /opt/conda/envs/*megahit*/bin/megahit | head -1')
# -m is explicit because MEGAHIT's default is a share of the whole node, not of this job.
tm megahit apptainer exec -B $T --env PATH=$(dirname $M):/usr/bin:/bin $SIF $M -1 $T/c1.fq.gz -2 $T/c2.fq.gz -t $N -m 80000000000 --min-contig-len 500 -o $T/mh 2>&1 | tail -3
awk '/^>/{if(l)print l;l=0;next}{l+=length}END{print l}' $T/mh/final.contigs.fa | awk '$1>=1000' | sort -nr | awk -v s=$S '{a[NR]=$1;t+=$1;if($1>=10000)b+=$1}END{for(i=1;i<=NR;i++){c+=a[i];if(c>=t/2){print "@@ " s,"contigs",NR,"bp",t,"N50",a[i],"max",a[1],"bp>=10kb",b+0;exit}}}'
# Match on file names only: the path itself contains "local".
G=$(cd $T/mh/intermediate_contigs; ls | grep -E '^k[0-9]+\.contigs\.fa$' | sort -V | tail -1); test -n "$G"
gzip -c $T/mh/intermediate_contigs/$G > $O/$S.${G%%.*}.unitigs.fa.gz
gzip -c $T/mh/final.contigs.fa > $O/.$S.tmp; cp $T/fastprep.json $O/$S.fastprep.json; mv $O/.$S.tmp $O/$S.fa.gz
