#!/bin/bash
# Run the mag-research solver on a bm-graph directory. Usage: ry_run.sh GRAPH_DIR OUT_DIR [solver options]
R=/tmp/claude-1000/s/416986548223/scratchpad/magresearch/repo; H=/data/dev/agentchat/kite-dependency-fleet-2026-11-17/binning/sources/magscot/hmm
g=$(realpath $1); mkdir -p $2; o=$(realpath $2); shift 2
export BM_ONEPHASE_LIB=$R/crates/bm-onephase/target/release/libbm_onephase.so BM_BM_SCG_M4=$R/crates/bm-scg-m4/target/release/bm-scg BM_SCG_THREADS=16
export BM_SCG_PFAM_HMM=$H/gtdbtk_rel207_Pfam-A.hmm BM_SCG_TIGR_HMM=$H/gtdbtk_rel207_tigrfam.hmm BM_DATA_DIR=$(dirname $o)/ry_data BM_SCRATCH_DIR=$(dirname $o)/ry_scratch PYTHONPATH=$R/python
mkdir -p $BM_DATA_DIR $BM_SCRATCH_DIR; cd $R/python && /usr/bin/time -f "## solver %e s %M KB" /data/scratch/envs/mag_research_rust/bin/python3 -m opus_onephase.run --tier $g --out $o "$@"
