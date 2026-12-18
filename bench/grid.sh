#!/bin/bash
# Try assembler settings on the simulated community and score each graph.
# Usage: grid.sh BINARY NAME="options" ...
cd "$(dirname "$0")"; b=$1; shift; A=""
for x in "$@"; do n=${x%%=*}; $b -1 reads_1.fq -2 reads_2.fq --threads 16 --min-contig 500 --k-list 21,33,55,77,99,127 ${x#*=} --out-fasta out/$n.fa --out-gfa out/$n.gfa > out/$n.log 2>&1 & 
  while [ $(jobs -r | wc -l) -ge 2 ]; do sleep 2; done; A="$A $n=out/$n.gfa"; done; wait; python3 score.py $A
