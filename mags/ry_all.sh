#!/bin/bash
# Graph, solver and refine step on every sample in a directory. Usage: ry_all.sh READS_DIR OUT_DIR [refine options]
# Reads are NAME_1.fq.gz and NAME_2.fq.gz. Needs the modules and env of ry_build.sbatch.
set -eo pipefail
P=/project/6043541/rec3141/sniffer; R=$P/ry/repo; H=$P/ry/hmm; in=$(realpath $1); mkdir -p $2; o=$(realpath $2); shift 2; n=${SLURM_CPUS_PER_TASK:-16}
export BM_ONEPHASE_LIB=$R/crates/bm-onephase/target/release/libbm_onephase.so BM_BM_SCG_M4=$R/crates/bm-scg-m4/target/release/bm-scg BM_SCG_THREADS=$n BM_SCG_PFAM_HMM=$H/gtdbtk_rel207_Pfam-A.hmm BM_SCG_TIGR_HMM=$H/gtdbtk_rel207_tigrfam.hmm BM_DATA_DIR=$o/data BM_SCRATCH_DIR=$o/scratch PYTHONPATH=$R/python
mkdir -p $o/data $o/scratch; pairs=$(ls $in/*_1.fq.gz | sort -V | sed 's/\(.*\)_1.fq.gz/\1_1.fq.gz,\1_2.fq.gz/' | paste -sd';')
[ -s $o/graph/unitig_prof.tsv ] || /usr/bin/time -v $R/crates/bm-graph/target/release/bm-graph --out $o/graph --threads $n --pairs "$pairs" --cpu > $o/graph.log 2>&1
[ -s $o/bins/contigs.paths.tsv ] || (cd $R/python && /usr/bin/time -v python -m opus_onephase.run --tier $o/graph --out $o/bins --no-uemb > $o/solver.log 2>&1)
/usr/bin/time -v python $P/ry/refine.py $o/graph $o/bins $o/refined "$@" > $o/refine.log 2>&1
