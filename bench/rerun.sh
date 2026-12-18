#!/bin/bash
# Regenerate every read set and repeat all assemblies and binnings, one after another.
E=/data/scratch/envs/mag_research_rust/bin; T=/tmp/claude-1000/s/416986548223/scratchpad; G=$T/magresearch/repo/crates/bm-graph/target/release/bm-graph
rm -rf out/ry* out/ref* out/tmpref out/base1 out/base2 out/spades
python3 simulate.py; python3 simulate.py 10 | tail -1; python3 simulate.py 10 ms2 | tail -1
cat reads_*.fq ms/*.fq ms2/*.fq | tr -cd '\000' | wc -c
one() { $G --out out/ry_graph$1 --threads 28 --pairs "$2" --cpu > out/ry_graph$1.log 2>&1; ./ry_run.sh out/ry_graph$1 out/ry_bins$1 --no-uemb > out/ry_bins$1.log 2>&1; $E/python3 refine.py out/ry_graph$1 out/ry_bins$1 out/ref$1 > out/ref$1.log 2>&1; COMMUNITY=$PWD/$3 $E/python3 score_bins.py ry_$1=out/ref$1/before ry_$1+refine=out/ref$1/after; }
pairs() { ls $1/*_1.fq | head -$2 | sed 's/\(.*\)_1.fq/\1_1.fq,\1_2.fq/' | paste -sd';'; }
one A10 "$(pairs ms 10)" community.tsv; one B10 "$(pairs ms2 10)" ms2/community.tsv
for n in 1 3 5; do one A$n "$(pairs ms $n)" community.tsv; one B$n "$(pairs ms2 $n)" ms2/community.tsv; done; one deep1 "reads_1.fq,reads_2.fq" community.tsv
./mb2.sh ms base1 28; $E/python3 score_bins.py megahit_metabat2_A10=out/base1/bins; ./mb2.sh ms2 base2 28; COMMUNITY=$PWD/ms2/community.tsv $E/python3 score_bins.py megahit_metabat2_B10=out/base2/bins
out/dbg1 -1 reads_1.fq -2 reads_2.fq --threads 28 --min-contig 500 --k-list 21,33,55,77,99,127 --bubble-ratio 0.05 --low-local-ratio 0.05 --weak-link-ratio 0.05 --out-fasta out/v1.fa --out-gfa out/v1.gfa > out/v1.log 2>&1
rm -rf out/mh; $T/asmsrc/megahit/build/megahit -1 reads_1.fq -2 reads_2.fq -t 28 -m 60000000000 --min-contig-len 200 -o out/mh 2>&1 | tail -1
PATH=/data/scratch/envs/parity-unicycler/bin:$PATH timeout 7200 metaspades.py --phred-offset 33 -1 reads_1.fq -2 reads_2.fq -t 28 -m 90 -o out/spades > out/spades.log 2>&1; tail -2 out/spades.log
A="ours=out/v1.gfa megahit=out/mh/final.contigs.fa ryan=out/ry_graphdeep1/unitig_graph.gfa"; for f in assembly_graph_with_scaffolds.gfa contigs.fasta first_pe_contigs.fasta; do [ -s out/spades/$f ] && A="$A spades_$f=out/spades/$f"; done; $E/python3 score.py $A
