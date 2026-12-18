#!/bin/bash
# Baseline: MEGAHIT co-assembly of all 20 CAMI 3 toy samples, reads mapped back per sample, MetaBAT2.
#SBATCH --account=def-rec3141
#SBATCH --time=1-12:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=192
#SBATCH --mem=740G
#SBATCH --output=/project/6043541/rec3141/sniffer/logs/cami_mb2.log
set -eo pipefail
P=/project/6043541/rec3141/sniffer; R=$P/cami3/reads; O=$P/cami3/mb2; T=$SLURM_TMPDIR; N=$SLURM_CPUS_PER_TASK; mkdir -p $O; module load apptainer
[ $(ls $R/*_2.fq.gz | wc -l) = 20 ] || { echo "samples missing"; exit 1; }
S=/project/6043541/GENICE/danaSeq/illumina_assembly/.danaseq-illumina-assembly.sif; X="apptainer exec -B $P,$T $S"
bin() { $X sh -c "ls /opt/conda/envs/*/bin/$1 | head -1"; }
MH=$(bin megahit); MM=$(bin minimap2); ST=$(bin samtools); JG=$(bin jgi_summarize_bam_contig_depths); MB=$(bin metabat2)
if [ ! -s $O/contigs.fa ]; then
  # MEGAHIT gets plain files: with gzipped input it can close a pipe before gzip finishes writing and abort on the SIGPIPE.
  mkdir -p $T/fq; df -h $T | tail -1; ls $R/*.fq.gz | xargs -P 40 -I{} sh -c 'gzip -dc {} > '$T'/fq/$(basename {} .gz)'
  apptainer exec -B $P,$T --env PATH=$(dirname $MH):/usr/bin:/bin $S $MH -1 $(ls $T/fq/*_1.fq | paste -sd,) -2 $(ls $T/fq/*_2.fq | paste -sd,) -t $N -m 700000000000 --min-contig-len 1000 -o $T/mh > $O/megahit.log 2>&1 || { tail -n 30 $O/megahit.log; exit 1; }
  tail -n 2 $O/megahit.log; cp $T/mh/final.contigs.fa $O/contigs.part; mv $O/contigs.part $O/contigs.fa; rm -rf $T/mh $T/fq
fi
$X $MM -x sr -I 100G -t $N -d $T/ref.mmi $O/contigs.fa 2>/dev/null; mkdir -p $T/bam
one() { b=$(basename $1 _1.fq.gz); $X sh -c "$MM -ax sr -t 40 $T/ref.mmi $1 ${1%_1.fq.gz}_2.fq.gz 2>/dev/null | $ST sort -@ 8 -m 2G -T $T/$b -o $T/bam/$b.bam -"; }
for f in $R/*_1.fq.gz; do while [ $(jobs -rp | wc -l) -ge 4 ]; do wait -n; done; one $f & done; wait
[ $(ls $T/bam/*.bam | wc -l) = 20 ]; $X sh -c "$JG --outputDepth $O/depth.txt $T/bam/*.bam" > $O/jgi.log 2>&1
mkdir -p $O/bins; $X $MB -i $O/contigs.fa -a $O/depth.txt -o $O/bins/bin -t $N | tail -1
