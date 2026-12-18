#!/bin/bash
# Simulate, assemble with every assembler one after another, score. Usage: run_all.sh
set -e; cd "$(dirname "$0")"; mkdir -p out
T=/tmp/claude-1000/s/416986548223/scratchpad
tm() { /usr/bin/time -f "## $1: %e s, %M KB" "${@:2}"; }
python3 simulate.py; ls -la reads_*.fq
for m in recount rescue graph; do tm v0_$m out/dbg0 -1 reads_1.fq -2 reads_2.fq --threads 28 --min-contig 500 --k-list 21,33,55,77,99,127 --junctions $m --out-fasta out/v0_$m.fa --out-gfa out/v0_$m.gfa 2>&1 | grep -E "k=127|^##|rror"; done
M=$T/asmsrc/megahit/build; [ -x $M/megahit ] || (cd $T/asmsrc/megahit && git submodule update --init -q; mkdir -p $M; cd $M; cmake -DCMAKE_BUILD_TYPE=Release .. >/dev/null && make -j16 2>&1 | tail -2)
rm -rf out/mh; tm megahit $M/megahit -1 reads_1.fq -2 reads_2.fq -t 28 -m 60000000000 --min-contig-len 200 -o out/mh 2>&1 | tail -2
rm -rf out/spades; export PATH=/data/scratch/envs/parity-unicycler/bin:$PATH; tm metaspades metaspades.py --phred-offset 33 -1 reads_1.fq -2 reads_2.fq -t 28 -m 90 -o out/spades > out/spades.log 2>&1 || true; tail -1 out/spades.log
A=""; for f in recount rescue graph; do A="$A v0_${f}_graph=out/v0_$f.gfa v0_${f}_contigs=out/v0_$f.fa"; done
A="$A megahit_contigs=out/mh/final.contigs.fa megahit_graph=out/mh/intermediate_contigs/k141.contigs.fa"
for f in assembly_graph_with_scaffolds.gfa contigs.fasta first_pe_contigs.fasta; do [ -s out/spades/$f ] && A="$A spades_$f=out/spades/$f"; done
/opt/miniforge3/bin/python3 score.py $A
