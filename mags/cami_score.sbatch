#!/bin/bash
# Strain scores for whichever CAMI 3 toy binnings exist.
#SBATCH --account=def-rec3141
#SBATCH --time=3:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=240G
#SBATCH --output=/project/6043541/rec3141/sniffer/logs/cami_score_%j.log
set -eo pipefail
P=/project/6043541/rec3141/sniffer; C=$P/cami3; module load StdEnv/2023 python/3.11 scipy-stack; mkdir -p $SLURM_TMPDIR/g $C/cov; tar xzf $C/ref/source_genomes.tar.gz -C $SLURM_TMPDIR/g --no-same-owner; tar xzf $C/ref/coverages.tar.gz -C $C/cov --no-same-owner
python - $SLURM_TMPDIR/g/source_genomes $C <<'PY'
import sys, os, re, glob, pandas as pd
g, c = sys.argv[1:]; key = lambda x: re.sub(r"^ASV[\d.]+_+", "", x).split("_genomic")[0]  # replicons of one assembly share this name
f = sorted(os.listdir(g)); pd.DataFrame([(key(x), "_".join(key(x).split("_")[:2]), f"{g}/{x}") for x in f]).to_csv(f"{c}/genomes.tsv", sep="\t", header=False, index=False)
D = pd.DataFrame({int(re.search(r"_(\d+)\.tsv", x)[1]): pd.read_csv(x, sep="\t", header=None, index_col=0)[1].groupby(level=0).sum() for x in glob.glob(f"{c}/cov/coverages/*.tsv")}).fillna(0).sort_index(axis=1)
print(len(f), "genome files;", len(set(D.index) - set(f)), "names with a depth but no file"); D.groupby([key(x) for x in D.index]).max().to_csv(f"{c}/depths.tsv", sep="\t", index_label="strain")
PY
A=""; for x in solver=$C/ry/refined/before refine=$C/ry/refined/after metabat=$C/mb2/bins person_solver=$C/person/all_before person_refine=$C/person/all_after single_v1=$C/single/v1 single_v2=$C/single/v2 single_mb_v1=$C/single/mb_v1 single_mb_v2=$C/single/mb_v2 person_mb2=$C/person/all_mb2 person_mb20=$C/person/all_mb20; do [ -n "$(ls ${x#*=} 2>/dev/null | head -1)" ] && A="$A $x"; done; echo "scoring:$A"
python $P/ry/score_big.py $C/genomes.tsv $C/depths.tsv $C/scores_$SLURM_JOB_ID.tsv $A
