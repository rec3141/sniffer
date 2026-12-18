#!/bin/bash -l
#SBATCH --account=def-rec3141
#SBATCH --job-name=sniffer-asm
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=250G
#SBATCH --output=logs/%x-%j.out
# Pilot: verify, clean and assemble one sample with the Rust tools; keep the clean reads so
# the assembler can be rerun. Usage: sbatch pilot_asm.sbatch RUN SAMPLE
set -euo pipefail
module load StdEnv/2023 apptainer rust/1.91.0
B=$SLURM_SUBMIT_DIR; R=$1; S=$2; T=$SLURM_TMPDIR; N=$SLURM_CPUS_PER_TASK
FQ=/project/6043541/rec3141/prjna449784/fastq; HG=/home/rec3141/scratch/databases/human_ref
O=$B/pilot/$S; mkdir -p $O $B/bin
A="apptainer exec -B $B,$T,$FQ,$(readlink -f $HG):$HG $B/danaseq-rust.sif"
tm() { /usr/bin/time -f "## $1: %e s wall, %M KB peak" "${@:2}"; }
echo "$R $S $(hostname)"
awk -F'\t' -v r=$R -v d=$FQ '$1==r{split($4,m,";"); print m[1]"  "d"/"r"_1.fastq.gz"; print m[2]"  "d"/"r"_2.fastq.gz"}' $B/src/PRJNA449784_md5.tsv > $T/md5
test $(wc -l < $T/md5) = 2; tm md5 md5sum -c $T/md5
if [ ! -s $O/clean_2.fq.gz ]; then
  tm fastprep $A fastprep-rs -1 $FQ/${R}_1.fastq.gz -2 $FQ/${R}_2.fastq.gz --out1 $T/q1.fq.gz --out2 $T/q2.fq.gz --qc-json $O/fastprep.json --threads $N 2>&1 | tail -30
  REF=$B/db/hg19_masked.bbidx; SAVE=; [ -s $REF ] || { REF=$HG/hg19_main_mask_ribo_animal_allplant_allfungus.fa.gz; SAVE="--save-index $T/hg.bbidx"; }
  tm dehost $A bbmap-rs dehost --ref $REF --in1 $T/q1.fq.gz --in2 $T/q2.fq.gz --outu1 $T/c1.fq.gz --outu2 $T/c2.fq.gz $SAVE --threads $N 2>&1 | tail -30
  [ -z "$SAVE" ] || cp $T/hg.bbidx $B/db/hg19_masked.bbidx
  cp $T/c1.fq.gz $O/clean_1.fq.gz; cp $T/c2.fq.gz $O/clean_2.fq.gz
fi
ls -la $T $O
( cd $T; tar xzf $B/src/dbg.tgz; cd dbg-asm-rs; cargo build --release --offline 2>&1 | tail -2; cargo test --release --offline 2>&1 | grep "test result"; cp target/release/dbg-asm-rs $B/bin/ )
tm dbg-asm $B/bin/dbg-asm-rs -1 $O/clean_1.fq.gz -2 $O/clean_2.fq.gz --threads $N --min-contig 1000 --out-fasta $O/dbg.fa --out-gfa $T/dbg.gfa --stats $O/dbg.json 2>&1
