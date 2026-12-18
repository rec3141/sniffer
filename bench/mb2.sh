#!/bin/bash
# MEGAHIT co-assembly + MetaBAT2 on a sample directory. Usage: mb2.sh DIR NAME [THREADS]
t=${3:-24}; o=out/$2; mkdir -p $o/bam $o/bins
[ -s $o/mh/final.contigs.fa ] || { rm -rf $o/mh; /tmp/claude-1000/s/416986548223/scratchpad/asmsrc/megahit/build/megahit -1 $(ls $1/*_1.fq | paste -sd,) -2 $(ls $1/*_2.fq | paste -sd,) -t $t -m 40000000000 --min-contig-len 1000 -o $o/mh 2>&1 | tail -1; }
for f in $1/*_1.fq; do b=$(basename $f _1.fq); /data/scratch/envs/parity-tools/bin/minimap2 -ax sr -t $t $o/mh/final.contigs.fa $f ${f%_1.fq}_2.fq 2>$o/mm.err | samtools sort -@ 4 -o $o/bam/$b.bam -; done; ls $o/bam | wc -l
/work/apps/metabat/bin/jgi_summarize_bam_contig_depths --outputDepth $o/depth.txt $o/bam/*.bam >/dev/null 2>&1
/work/apps/metabat/bin/metabat2 -i $o/mh/final.contigs.fa -a $o/depth.txt -o $o/bins/bin -t $t 2>&1 | tail -1; rm -rf $o/bam
