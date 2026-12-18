#!/bin/bash -l
#SBATCH --account=def-rec3141
#SBATCH --job-name=sniffer-setup
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=logs/%x-%j.out
# Pull the danaseq-rust container, build the frozen v5 binners, collect CheckM2 models,
# and print what each tool reports. Submit from the sniffer directory on Fir.
set -euo pipefail
module load StdEnv/2023 apptainer rust/1.91.0
B=$SLURM_SUBMIT_DIR; DB=/home/rec3141/scratch/databases
GENICE=/project/6043541/GENICE/danaSeq
T=$SLURM_TMPDIR; export APPTAINER_CACHEDIR=$T/cache APPTAINER_TMPDIR=$T
[ -f $B/danaseq-rust.sif ] || { apptainer pull $T/d.sif docker://ghcr.io/rec3141/danaseq-rust@sha256:6df3f83879f67067a1e5c51de893e4912ac70a612b61adc3e6d2f1330fbae350 && mv $T/d.sif $B/danaseq-rust.sif; }
cd $T
echo "40fd69f7942732ae6ada68eca4ed0405c72b3c7cbc3f63d4fbf7ac8379fcb81f  $B/src/floe-v5-candidate-e2991f1.tar
a942dfd94ccb7afa3d6d9fcec02a9e767c5cebf3fc2f5cb0cdbde742d86045b6  $B/src/sextant-v5-candidate-ec54a05.tar
aaff9e91af44d671a613e3919fdf3b7987be4fc8586241e550d6b5a73be39a82  $B/src/tessera-bin-v0.5.3-candidate-55e85df.tar" | sha256sum -c
for t in floe-v5-candidate-e2991f1:floe sextant-v5-candidate-ec54a05:sextant tessera-bin-v0.5.3-candidate-55e85df:tessera-bin; do
  mkdir -p b/${t#*:}; tar xf $B/src/${t%:*}.tar -C b/${t#*:}
  ( cd $(dirname $(find b/${t#*:} -maxdepth 2 -name Cargo.toml | head -1)); cargo build --release --locked --offline 2>&1 | tail -2
    cp target/release/${t#*:} $B/bin/; if [ -d db ]; then mkdir -p $B/db/sextant; cp db/* $B/db/sextant/; fi )
done
apptainer exec $GENICE/mag_analysis/.danaseq-mag-analysis.sif sh -c 'find /opt -path "*checkm2*" \( -name "*.gbm" -o -name "*.keras" -o -name "scaler.sav" -o -name "*.json" -o -name "*.npz" -o -name "*.pkl" \)' > models.txt; cat models.txt
mkdir -p $B/db/checkm2; apptainer exec -B $B $GENICE/mag_analysis/.danaseq-mag-analysis.sif sh -c "cp \$(cat $T/models.txt) $B/db/checkm2/" || true
sha256sum $B/bin/* $B/danaseq-rust.sif | tee $B/bin.sha256
A="apptainer exec -B $B $B/danaseq-rust.sif"
$A danaseq-rs doctor 2>&1 | tail -15
$A danaseq-rs mag-run --help 2>&1 | head -60 || true
for x in "checkm2-rs predict" "kofam-emapper-rs kofam" "bbmap-rs" "strobe-rs" "binette-rs" "gtdb-place-rs" "bakta-annot-rs" "keggpath-rs merge" "keggpath-rs modules" "nclb-peel-rs"; do echo "## $x"; $A $x --help 2>&1 | head -5; done
for b in floe sextant tessera-bin; do echo "## $b"; ldd $B/bin/$b | grep -i "not found" || true; $B/bin/$b --help 2>&1 | head -3 || true; done
apptainer exec $GENICE/illumina_assembly/.danaseq-illumina-assembly.sif sh -c 'find / -name "megahit" -type f -o -name megahit -type l 2>/dev/null | head'
module spider megahit 2>&1 | grep -E "megahit/" | head
unsquashfs -l $DB/kofam-db.sqsh | head -8
