#!/bin/bash -l
#SBATCH --account=def-rec3141
#SBATCH --job-name=sniffer-recall
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=200G
#SBATCH --output=logs/%x-%j.out
# Gene-by-gene KO agreement of protalign-rs with DIAMOND, at CheckM2's cutoffs, on one sample's
# genes, for several caps on postings per seed. Needs pilot/SAMPLE/recall from protalign_missing.sbatch. Usage: sbatch protalign_recall.sbatch SAMPLE
set -euo pipefail
module load StdEnv/2023 apptainer rust/1.91.0
B=$SLURM_SUBMIT_DIR; T=$SLURM_TMPDIR; cd $T; df -h $T | tail -1
D=$(readlink -f /home/rec3141/scratch/databases/checkm2_db/CheckM2_database)/uniref100.KO.1.dmnd
SIF=/project/6043541/GENICE/danaSeq/mag_analysis/.danaseq-mag-analysis.sif
X="apptainer exec -B $T,$(dirname $D) $SIF $(apptainer exec $SIF sh -c 'ls /opt/conda/envs/*/bin/diamond | head -1')"
tm() { /usr/bin/time -f "## $1: %e s wall, %M KB peak" "${@:2}"; }
O=$B/pilot/$1/recall; Q=$T/proteins.faa; zcat $O/proteins.faa.gz > $Q; zcat $O/ref.tsv.gz > ref.tsv
tar xzf $B/src/protalign3.tgz; (cd protalign-rs; cargo build --release --offline 2>&1 | tail -1); P=$T/protalign-rs/target/release/protalign-rs
CUT="-k 1 --query-cover 80 --subject-cover 80 --id 30 -e 1e-05"
$X getseq -d $D -o $T/ko.faa 2>/dev/null
tm dropped $P blastp --db $B/db/checkm2/uniref100.KO.pdbidx --query $Q -o $T/dropped.tsv $CUT -t 32
for c in 100 500; do
  tm makedb$c $P makedb --in $T/ko.faa --db $T/i.pdbidx --sensitive --max-seed-freq $c --threads 16; ls -la $T/i.pdbidx
  tm thin$c $P blastp --db $T/i.pdbidx --query $Q -o $T/thin$c.tsv $CUT -t 32; rm $T/i.pdbidx
done
python3 - dropped thin100 thin500 <<'P'
import sys
def load(f):
    r = {}
    for l in open(f, encoding="utf-8"):
        p = l.rstrip("\n").split("\t"); r.setdefault(p[0], (p[1].split("~")[-1], p[1], float(p[2])))
    return r
ref = load("ref.tsv"); print("@@ diamond genes with a hit", len(ref), "example", next(iter(ref.values())))
for n in sys.argv[1:]:
    q = load(n + ".tsv"); both = ref.keys() & q.keys()
    same = sum(ref[g][0] == q[g][0] for g in both); d = [q[g][2] - ref[g][2] for g in both]
    print(f"@@ {n}: genes {len(q)} found {len(both)/len(ref):.4f} of diamond's, same KO {same/len(both):.4f}, same KO overall {same/len(ref):.4f}, extra {len(q.keys()-ref.keys())}, mean identity diff {sum(d)/len(d):.2f}")
P
