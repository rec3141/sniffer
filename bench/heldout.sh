#!/bin/bash
# Build community C (held out from all tuning) and run the graph and solver on its first 3, 5 and 10 samples.
G=/tmp/claude-1000/s/416986548223/scratchpad/magresearch/repo/crates/bm-graph/target/release/bm-graph
python3 simulate.py 10 ms3 | tail -1
for n in 3 5 10; do p=$(ls ms3/*_1.fq | head -$n | sed 's/\(.*\)_1.fq/\1_1.fq,\1_2.fq/' | paste -sd';')
$G --out out/ry_graphC$n --threads 28 --pairs "$p" --cpu > out/ry_graphC$n.log 2>&1; ./ry_run.sh out/ry_graphC$n out/ry_binsC$n --no-uemb > out/ry_binsC$n.log 2>&1; echo C$n bins: $(cut -f1 out/ry_binsC$n/contigs.paths.tsv | sed 's/_c.*//' | sort -u | wc -l); done
