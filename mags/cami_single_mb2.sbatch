#!/bin/bash
# Baseline for cami_single.sbatch: MEGAHIT and MetaBAT2 on one sample.
#SBATCH --account=def-rec3141
#SBATCH --array=0-19
#SBATCH --time=6:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=48
#SBATCH --mem=180G
#SBATCH --output=/project/6043541/rec3141/sniffer/logs/cami_single_mb2_%a.log
set -eo pipefail
P=/project/6043541/rec3141/sniffer; C=$P/cami3; R=$C/reads; T=$SLURM_TMPDIR; N=$SLURM_CPUS_PER_TASK; module load apptainer
v=$SLURM_ARRAY_TASK_ID; O=$C/single/s$v/mb2; mkdir -p $O $T/bam $T/fq
S=/project/6043541/GENICE/danaSeq/illumina_assembly/.danaseq-illumina-assembly.sif; X="apptainer exec -B $P,$T $S"
bin() { $X sh -c "ls /opt/conda/envs/*/bin/$1 | head -1"; }
MH=$(bin megahit); MM=$(bin minimap2); ST=$(bin samtools); JG=$(bin jgi_summarize_bam_contig_depths); MB=$(bin metabat2)
if [ ! -s $O/contigs.fa ]; then
  # MEGAHIT gets plain files: with gzipped input it can close a pipe before gzip finishes writing and abort on the SIGPIPE.
  for s in $v; do for m in 1 2; do gzip -dc $R/s${s}_$m.fq.gz > $T/fq/s${s}_$m.fq & done; done; wait
  apptainer exec -B $P,$T --env PATH=$(dirname $MH):/usr/bin:/bin $S $MH -1 $(ls $T/fq/*_1.fq | paste -sd,) -2 $(ls $T/fq/*_2.fq | paste -sd,) -t $N -m 170000000000 --min-contig-len 1000 -o $T/mh > $O/megahit.log 2>&1 || { tail -n 30 $O/megahit.log; exit 1; }
  cp $T/mh/final.contigs.fa $O/contigs.part; mv $O/contigs.part $O/contigs.fa; rm -rf $T/mh $T/fq
fi
$X sh -c "$MM -ax sr -t 40 $O/contigs.fa $R/s${v}_1.fq.gz $R/s${v}_2.fq.gz 2>/dev/null | $ST sort -@ 8 -m 2G -T $T/s$v -o $T/bam/s$v.bam -"
$X $JG --outputDepth $O/depth.txt $T/bam/s$v.bam > $O/jgi.log 2>&1; mkdir -p $O/bins; $X $MB -i $O/contigs.fa -a $O/depth.txt -o $O/bins/bin -t $N | tail -n 1
# v1 and v2 hold the first and second visit of each person.
case $v in 0|2|3|4|6|9|10|11|14|17) A=$C/single/mb_v1;; *) A=$C/single/mb_v2;; esac
mkdir -p $A; for f in $O/bins/*.fa; do ln -sf $f $A/s${v}_$(basename $f); done
