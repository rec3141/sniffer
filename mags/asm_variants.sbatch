#!/bin/bash -l
#SBATCH --account=def-rec3141
#SBATCH --job-name=sniffer-asmvar
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=120G
#SBATCH --array=0-3
#SBATCH --output=logs/%x-%A_%a.out
# Assemble one sample's clean reads under different k lists and junction modes.
# Usage: sbatch asm_variants.sbatch SAMPLE
set -euo pipefail
module load StdEnv/2023 rust/1.91.0
B=$SLURM_SUBMIT_DIR; T=$SLURM_TMPDIR; O=$B/pilot/$1
NAMES=(k127_rescue k127_graph k8step_rescue k8step_graph)
ARGS=("--k-list 21,33,55,77,99,127 --junctions rescue" "--k-list 21,33,55,77,99,127 --junctions graph" "--k-list 21,29,39,59,79,99,119,127 --junctions rescue" "--k-list 21,29,39,59,79,99,119,127 --junctions graph")
V=${NAMES[$SLURM_ARRAY_TASK_ID]}
mkdir $T/src; tar xzf $B/src/asm2.tgz -C $T/src; (cd $T/src/dbg-asm-rs; cargo build --release --offline 2>&1 | tail -1)
/usr/bin/time -f "## $V: %e s wall, %M KB peak" $T/src/dbg-asm-rs/target/release/dbg-asm-rs -1 $O/clean_1.fq.gz -2 $O/clean_2.fq.gz --threads 32 --min-contig 1000 ${ARGS[$SLURM_ARRAY_TASK_ID]} --out-fasta $T/$V.fa --stats $O/$V.json 2>&1
cp $T/$V.fa $O/
# Scaffold gaps are cut out (runs of N split a contig) so the numbers compare with MEGAHIT's.
for f in $O/dbg.fa $O/megahit.fa $O/$V.fa; do awk '/^>/{print "";next}{printf "%s",$0}END{print ""}' $f | tr 'nN' '\n\n' | awk 'length>=1000{print length}' | sort -nr | awk -v f=$(basename $f) '{a[NR]=$1;s+=$1;if($1>=10000)t+=$1}END{for(i=1;i<=NR;i++){c+=a[i];if(c>=s/2){print "@@",f,"contigs",NR,"bp",s,"N50",a[i],"max",a[1],"bp>=10kb",t;exit}}}'; done
