#!/bin/bash
# Usage: sweep.sh "SETTINGS" ...   Runs refine.py with each set of options on every community and sample count.
E=/data/scratch/envs/mag_research_rust/bin/python3
run() { k=$1; shift; t=$(echo "$*" | tr -d ' =.'); o=out/sw/$k$t; $E refine.py out/ry_graph$k out/ry_bins$k $o "$@" > $o.log 2>&1 || tail -3 $o.log; c=community.tsv; [ ${k:0:1} = B ] && c=ms2/community.tsv; [ ${k:0:1} = C ] && c=ms3/community.tsv
  COMMUNITY=$PWD/$c $E score_bins.py x=$o/after > $o.score; rm -rf $o; echo "$k | $* | $(grep -o 'mean strain F1.*' $o.score)"; }
mkdir -p out/sw; export OMP_NUM_THREADS=3; for k in ${SETS:-A3 B3 A5 B5 A10 B10}; do for s in "$@"; do while [ $(jobs -r | wc -l) -ge 8 ]; do sleep .3; done; run $k $s & done; done; wait
