#!/bin/bash -l
#SBATCH --account=def-rec3141
#SBATCH --job-name=sniffer-pdb
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=120G
#SBATCH --output=logs/%x-%j.out
# Convert the CheckM2 DIAMOND database into a protalign-rs index.
set -euo pipefail
module load StdEnv/2023 apptainer
B=$SLURM_SUBMIT_DIR; T=$SLURM_TMPDIR; D=$(readlink -f /home/rec3141/scratch/databases/checkm2_db/CheckM2_database)
SIF=/project/6043541/GENICE/danaSeq/mag_analysis/.danaseq-mag-analysis.sif
X=$(apptainer exec $SIF sh -c 'ls /opt/conda/envs/*/bin/diamond | head -1')
apptainer exec -B $D,$T $SIF $X getseq -d $D/uniref100.KO.1.dmnd -o $T/ko.faa
grep -c '>' $T/ko.faa; head -c 300 $T/ko.faa; ls -la $T/ko.faa
/usr/bin/time -f "## makedb %e s %M KB" apptainer exec -B $T $B/danaseq-rust.sif protalign-rs makedb --in $T/ko.faa --db $T/uniref100.KO.pdbidx --sensitive
ls -la $T; mkdir -p $B/db/checkm2; cp $T/uniref100.KO.pdbidx $B/db/checkm2/
