#!/bin/bash -l
#SBATCH --account=def-rec3141
#SBATCH --job-name=sniffer-cm2ref
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=120G
#SBATCH --output=logs/%x-%j.out
# Yardstick only: score a sample's bins with CheckM2's own DIAMOND database and compare with the
# protalign-rs scores in mags/SAMPLE/checkm2.tsv. Usage: sbatch checkm2_yardstick.sbatch SAMPLE
set -euo pipefail
module load StdEnv/2023 apptainer rust/1.91.0
B=$SLURM_SUBMIT_DIR; T=$SLURM_TMPDIR; O=$B/mags/$1
D=$(readlink -f /home/rec3141/scratch/databases/checkm2_db/CheckM2_database)
SIF=/project/6043541/GENICE/danaSeq/mag_analysis/.danaseq-mag-analysis.sif
mkdir $T/bin $T/src $T/all; tar xzf $B/src/rustfix.tgz -C $T/src; tar xzf $O/binning.tar.gz -C $T bins
for c in checkm2-rs orfcall-rs; do (cd $T/src/$c; cargo build --release --offline 2>&1 | tail -1; cp target/release/$c $T/bin/); done
printf '#!/bin/bash\nexec apptainer exec -B %s,%s %s %s "$@"\n' $T $D $SIF $(apptainer exec $SIF sh -c 'ls /opt/conda/envs/*/bin/diamond | head -1') > $T/bin/diamond; chmod +x $T/bin/diamond
for d in $T/bins/*/; do n=$(basename $d); for f in $d*.fa; do ln $f "$T/all/$n@$(basename $f)"; done; done
/usr/bin/time -f "## checkm2+diamond: %e s wall, %M KB peak" env PATH=$T/bin:$PATH CHECKM2_MODELS_DIR=$B/db/checkm2 CHECKM2_DATA_DIR=$B/db/checkm2 $T/bin/checkm2-rs predict -i $T/all -x fa -o $T/cm2 --database_path $D/uniref100.KO.1.dmnd --gene-caller orfcall-rs -t 32 --remove_intermediates --quiet
cp $T/cm2/quality_report.tsv $O/checkm2_diamond.tsv
python3 - $O/checkm2.tsv $O/checkm2_diamond.tsv <<'P'
import sys
r = [{l.split("\t")[0]: tuple(map(float, l.split("\t")[1:3])) for l in list(open(f))[1:]} for f in sys.argv[1:]]
k = sorted(set(r[0]) & set(r[1])); n = len(k)
for i, w in enumerate(("completeness", "contamination")):
    d = sorted(r[0][x][i] - r[1][x][i] for x in k)
    print(f"@@ {w}: n {n} mean diff {sum(d)/n:.2f} median {d[n//2]:.2f} range {d[0]:.2f}..{d[-1]:.2f} mean abs {sum(map(abs,d))/n:.2f}")
t = lambda q: "HQ" if q[0] > 90 and q[1] < 5 else "MQ" if q[0] >= 50 and q[1] < 10 else "LQ"
c = {}
for x in k: c[t(r[0][x]), t(r[1][x])] = c.get((t(r[0][x]), t(r[1][x])), 0) + 1
print("@@ tiers (protalign, diamond):", c)
P
