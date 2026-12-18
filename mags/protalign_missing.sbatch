#!/bin/bash -l
#SBATCH --account=def-rec3141
#SBATCH --job-name=sniffer-missing
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=200G
#SBATCH --output=logs/%x-%j.out
# What do the genes protalign-rs misses have in common? Keeps the hit tables in pilot/SAMPLE/recall.
# Usage: sbatch protalign_missing.sbatch SAMPLE
set -euo pipefail
module load StdEnv/2023 apptainer rust/1.91.0
B=$SLURM_SUBMIT_DIR; T=$SLURM_TMPDIR; cd $T; O=$B/pilot/$1/recall; mkdir -p $O
D=$(readlink -f /home/rec3141/scratch/databases/checkm2_db/CheckM2_database)/uniref100.KO.1.dmnd
SIF=/project/6043541/GENICE/danaSeq/mag_analysis/.danaseq-mag-analysis.sif
X="apptainer exec -B $T,$(dirname $D) $SIF $(apptainer exec $SIF sh -c 'ls /opt/conda/envs/*/bin/diamond | head -1')"
tar xzf $B/mags/$1/binning.tar.gz run/02_orfcall; Q=$T/run/02_orfcall/proteins.faa
tar xzf $B/src/protalign2.tgz; (cd protalign-rs; cargo build --release --offline 2>&1 | tail -1); P=$T/protalign-rs/target/release/protalign-rs
COV="--query-cover 80 --subject-cover 80 --id 30"; I=$B/db/checkm2/uniref100.KO.pdbidx
$X blastp --outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen --query $Q -o ref.tsv --threads 32 --db $D -k 1 $COV -e 1e-05 --block-size 2.0 --tmpdir $T --quiet
$P blastp --db $I --query $Q -o k1.tsv -k 1 $COV -e 1e-05 -t 32
$P blastp --db $I --query $Q -o k25.tsv -k 25 $COV -e 1e-05 -t 32
$P blastp --db $I --query $Q -o k25_nocov.tsv -k 25 -e 1e-05 -t 32
$P blastp --db $I --query $Q -o k25_loose.tsv -k 25 -e 10 -t 32
gzip -f *.tsv; cp *.tsv.gz $O/; gzip -c $Q > $O/proteins.faa.gz
python3 - <<'P'
import gzip
def load(f):
    r = {}
    for l in gzip.open(f, "rt"):
        p = l.rstrip("\n").split("\t"); r.setdefault(p[0], []).append(p)
    return r
ref = load("ref.tsv.gz"); q = {n: load(n + ".tsv.gz") for n in ("k1", "k25", "k25_nocov", "k25_loose")}
ko = lambda p: p[1].split("~")[-1]
for n, h in q.items():
    b = ref.keys() & h.keys()
    print(f"@@ {n}: found {len(b)/len(ref):.4f}, same KO (top hit) {sum(ko(ref[g][0]) == ko(h[g][0]) for g in b)/len(b):.4f}")
miss = [g for g in ref if g not in q["k1"]]
def table(name, f, edges):
    for lo, hi in zip(edges, edges[1:]):
        a = [g for g in ref if lo <= f(ref[g][0]) < hi]
        if a: print(f"@@ {name} {lo}-{hi}: genes {len(a)} missed {sum(g not in q['k1'] for g in a)/len(a):.3f}")
table("identity", lambda p: float(p[2]), [30, 40, 50, 60, 70, 80, 90, 101])
table("query length", lambda p: int(p[12]), [0, 60, 100, 200, 400, 800, 99999])
table("bitscore", lambda p: float(p[11]), [0, 50, 60, 80, 100, 150, 200, 400, 99999])
print("@@ missed", len(miss), {n: sum(g in h for g in miss) for n, h in q.items()})
for g in miss[:: max(1, len(miss) // 12)]: print("@@ eg", *ref[g][0][1:], "|", q["k25_loose"].get(g, [["none"]])[0][1:])
P
