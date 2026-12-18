#!/bin/bash
# Baseline for cami_person.sbatch: MEGAHIT per person, MetaBAT2 with depths from that person's two samples (mb2) and from all 20 (mb20).
#SBATCH --account=def-rec3141
#SBATCH --array=0-9
#SBATCH --time=20:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=48
#SBATCH --mem=180G
#SBATCH --output=/project/6043541/rec3141/sniffer/logs/cami_person_mb2_%a.log
set -eo pipefail
P=/project/6043541/rec3141/sniffer; C=$P/cami3; R=$C/reads; T=$SLURM_TMPDIR; N=$SLURM_CPUS_PER_TASK; module load apptainer
V=(0,1 2,7 3,5 4,8 6,19 9,12 10,15 11,13 14,16 17,18); p=$SLURM_ARRAY_TASK_ID; v=${V[$p]//,/ }; O=$C/person/p$p/mb2; mkdir -p $O $T/bam $T/fq
S=/project/6043541/GENICE/danaSeq/illumina_assembly/.danaseq-illumina-assembly.sif; X="apptainer exec -B $P,$T $S"
bin() { $X sh -c "ls /opt/conda/envs/*/bin/$1 | head -1"; }
MH=$(bin megahit); MM=$(bin minimap2); ST=$(bin samtools); JG=$(bin jgi_summarize_bam_contig_depths); MB=$(bin metabat2)
if [ ! -s $O/contigs.fa ]; then
  # MEGAHIT gets plain files: with gzipped input it can close a pipe before gzip finishes writing and abort on the SIGPIPE.
  for s in $v; do for m in 1 2; do gzip -dc $R/s${s}_$m.fq.gz > $T/fq/s${s}_$m.fq & done; done; wait
  apptainer exec -B $P,$T --env PATH=$(dirname $MH):/usr/bin:/bin $S $MH -1 $(ls $T/fq/*_1.fq | paste -sd,) -2 $(ls $T/fq/*_2.fq | paste -sd,) -t $N -m 170000000000 --min-contig-len 1000 -o $T/mh > $O/megahit.log 2>&1 || { tail -n 30 $O/megahit.log; exit 1; }
  cp $T/mh/final.contigs.fa $O/contigs.part; mv $O/contigs.part $O/contigs.fa; rm -rf $T/mh $T/fq
fi
for s in $(seq 0 19); do $X sh -c "$MM -ax sr -t 40 $O/contigs.fa $R/s${s}_1.fq.gz $R/s${s}_2.fq.gz 2>/dev/null | $ST sort -@ 8 -m 2G -T $T/s$s -o $T/bam/s$s.bam -"; done
[ $(ls $T/bam/*.bam | wc -l) = 20 ]
$X $JG --outputDepth $O/depth2.txt $(for s in $v; do echo $T/bam/s$s.bam; done) > $O/jgi.log 2>&1; $X sh -c "$JG --outputDepth $O/depth20.txt $T/bam/*.bam" >> $O/jgi.log 2>&1
for k in 2 20; do mkdir -p $O/bins$k $C/person/all_mb$k; $X $MB -i $O/contigs.fa -a $O/depth$k.txt -o $O/bins$k/bin -t $N | tail -n 1; for f in $O/bins$k/*.fa; do ln -sf $f $C/person/all_mb$k/p${p}_$(basename $f); done; done
