#!/bin/bash
# MEGAHIT co-assembly, minimap2 depths and MetaBAT2 on the ten samples; then mag-research on sample subsets.
T=/tmp/claude-1000/s/416986548223/scratchpad; E=/data/scratch/envs/mag_research_rust/bin; B=/data/scratch/envs/parity-tools/bin
export PATH=$PATH:$B
rm -rf out/mh10 out/mb2; $T/asmsrc/megahit/build/megahit -1 $(ls ms/*_1.fq | paste -sd,) -2 $(ls ms/*_2.fq | paste -sd,) -t 16 -m 40000000000 --min-contig-len 1000 -o out/mh10 2>&1 | tail -2
mkdir -p out/bam out/mb2; for i in 01 02 03 04 05 06 07 08 09 10; do /data/scratch/envs/parity-tools/bin/minimap2 -ax sr -t 16 out/mh10/final.contigs.fa ms/s${i}_1.fq ms/s${i}_2.fq 2>/dev/null | samtools sort -@ 4 -o out/bam/$i.bam - 2>/dev/null; done
J=$(which jgi_summarize_bam_contig_depths || ls /work/apps/metabat/bin/jgi*); $J --outputDepth out/mb2.depth out/bam/*.bam 2>&1 | tail -1
/work/apps/metabat/bin/metabat2 -i out/mh10/final.contigs.fa -a out/mb2.depth -o out/mb2/bin -t 16 2>&1 | tail -1; rm -rf out/bam
for n in 1 3 5; do P=$(ls ms/*_1.fq | head -$n | sed 's/\(.*\)_1.fq/\1_1.fq,\1_2.fq/' | paste -sd';'); $T/magresearch/repo/crates/bm-graph/target/release/bm-graph --out out/ry_graph$n --threads 16 --pairs "$P" --cpu > out/ry_graph$n.log 2>&1; ./ry_run.sh out/ry_graph$n out/ry_bins$n --no-uemb > out/ry_bins$n.log 2>&1; done
$T/magresearch/repo/crates/bm-graph/target/release/bm-graph --out out/ry_graphP --threads 16 --pairs "reads_1.fq,reads_2.fq" --cpu > out/ry_graphP.log 2>&1; ./ry_run.sh out/ry_graphP out/ry_binsP --no-uemb > out/ry_binsP.log 2>&1
$E/python3 score_bins.py megahit_metabat2_10=out/mb2 ry_1sample=out/ry_bins1/kept_bins ry_3samples=out/ry_bins3/kept_bins ry_5samples=out/ry_bins5/kept_bins ry_1deep_sample=out/ry_binsP/kept_bins
