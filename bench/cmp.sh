#!/bin/bash
# Usage: cmp.sh "OPTIONS" [SET ...]   Score refine.py with OPTIONS (full per-strain output in out/cmp/).
E=/data/scratch/envs/mag_research_rust/bin/python3; o=$1; shift; mkdir -p out/cmp; t=$(echo "$o" | tr -d ' =.'); export OMP_NUM_THREADS=3
for k in ${@:-A3 B3 C3 A5 B5 C5 A10 B10 C10}; do ( case $k in A*) c=community.tsv;; B*) c=ms2/community.tsv;; C*) c=ms3/community.tsv;; esac; d=out/cmp/$k$t
$E refine.py out/ry_graph$k out/ry_bins$k $d $o > $d.log 2>&1; COMMUNITY=$PWD/$c $E score_bins.py solver=$d/before refine=$d/after > $d.score; echo "$k | $o | $(grep -o '[a-z]*: .*F1 .*' $d.score | grep bins | sed 's/ bins.*F1/ bins F1/' | paste -sd' ')"; rm -rf $d ) & done; wait
