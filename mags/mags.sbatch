#!/bin/bash -l
#SBATCH --account=def-rec3141
#SBATCH --job-name=sniffer-mags
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=250G
#SBATCH --output=logs/%x-%j.out
# Map, bin, refine and annotate one assembled sample with danaseq-rust plus floe, mosaic
# (tessera-bin) and sextant. Usage: sbatch mags.sbatch SAMPLE ASSEMBLY.fa CLEAN_1.fq.gz CLEAN_2.fq.gz
# Work happens on the node; results land in mags/SAMPLE/ with the many small files packed
# into bins.tar.gz, because /project has a file-count quota.
set -euo pipefail
module load StdEnv/2023 apptainer rust/1.91.0
B=$SLURM_SUBMIT_DIR; S=$1; N=$SLURM_CPUS_PER_TASK; T=$SLURM_TMPDIR; W=$T/w; O=$B/mags/$S
mkdir -p $W $O; DB=$B/db
KO=$T/kofam; mkdir -p $KO; unsquashfs -q -n -f -d $KO /home/rec3141/scratch/databases/kofam-db.sqsh
KL=$(find $KO -name ko_list | head -1); KP=$(find $KO -type d -name profiles | head -1)
A="apptainer exec -B $B,$T --env DANASEQ_HMM_DB=$DB/sextant/domain_207.hmm,CHECKM2_MODELS_DIR=$DB/checkm2,CHECKM2_DATA_DIR=$DB/checkm2,BINNER_DB=$DB/sextant $B/danaseq-rust.sif"
tm() { /usr/bin/time -f "## $1: %e s wall, %M KB peak" "${@:2}"; }
echo "$S $(hostname)"; cp $2 $W/asm.fa; cp $3 $T/c1.fq.gz; cp $4 $T/c2.fq.gz

tm strobe $A strobe-rs map -t $N -U -o $W/map.sam $W/asm.fa $T/c1.fq.gz $T/c2.fq.gz
tm covdepth $A covdepth-rs -t $N -o $W/depths.txt $W/map.sam; rm $W/map.sam
head -3 $W/depths.txt
tm mag-run $A danaseq-rs mag-run --fasta $W/asm.fa --depths $W/depths.txt --outdir $W/run --threads $N
M=$W/run/03_hmmscan; C=$W/run/06_consensus7; mkdir -p $C $W/ours

# In-house binners: hard bins (top p >= 0.5, >= 200 kb), then the same peeling step mag-run
# gives its own binners.
for b in floe tessera-bin sextant; do
  tm $b env BINNER_DB=$DB/sextant $B/bin/$b --fasta $W/asm.fa --depth $W/depths.txt --threads $N --out $W/ours/$b
  python3 $B/src/hardbins.py $W/asm.fa $W/ours/$b/memberships.tsv $W/ours/$b/hard
  awk -F'\t' 'NR>1&&$4==1{print $1"\t"$2}' $W/ours/$b/hard/hard_assign.tsv > $W/run/04_binners/$b.tsv
  $A nclb-peel-rs --fasta $W/asm.fa --depths $W/depths.txt --markers $M/markers.json --marker-sets $M/marker_sets.json \
    --bins $W/run/04_binners/$b.tsv --mode full --threads $N --seed 42 -o $W/run/05_peel/${b}_peeled.tsv --report $W/run/05_peel/${b}_report.json
done
IN=$(for f in $W/run/05_peel/*_peeled.tsv; do [ -s $f ] && echo $f; done)
tm binette7 $A binette-rs --contigs-meta $W/asm.fa --markers $M/markers.json --marker-sets $M/marker_sets.json --binners $IN --out $C/binette.tsv --summary-tsv $C/binette_summary.tsv -t $N
tm magscot7 $A magscot-rs consensus --bins $(for f in $IN; do echo -n "$(basename $f _peeled.tsv)=$f,"; done | sed 's/,$//') --markers $M/markers.json --marker-sets $M/marker_sets.json --fasta $W/asm.fa -o $C/magscot.tsv --summary $C/magscot_summary.tsv --refine --threads $N

# CheckM2 on every binner's raw output and both consensus sets, so they can be compared.
python3 - $W/asm.fa $W/bins $W/run/04_binners/*.tsv $C/binette.tsv $C/magscot.tsv <<'P'
import sys, os, collections
fa, out, tsvs = sys.argv[1], sys.argv[2], sys.argv[3:]
seq, n = {}, None
for l in open(fa):
    if l[0] == ">": n = l[1:].split()[0]; seq[n] = []
    else: seq[n].append(l.strip())
seq = {k: "".join(v) for k, v in seq.items()}
for t in tsvs:
    name = os.path.basename(t)[:-4]; bins = collections.defaultdict(list)
    for l in open(t):
        c, b = l.rstrip("\n").split("\t")[:2]
        if c in seq: bins[b].append(c)
    os.makedirs(f"{out}/{name}"); k = 0
    for b, cs in sorted(bins.items()):
        if sum(len(seq[c]) for c in cs) < 200_000: continue
        k += 1
        with open(f"{out}/{name}/{b}.fa", "w") as f:
            for c in cs: f.write(f">{c}\n{seq[c]}\n")
    print(name, k, "bins >= 200 kb")
P
# Keep the binning before the long scoring step, so a failure there loses nothing.
cp $C/*.tsv $O/; tar czf $O/binning.tar.gz -C $W bins run/02_orfcall run/03_hmmscan run/04_binners run/05_peel
# One pass over all bins (named SET@BIN) because the 82 GB search index is loaded per run.
mkdir -p $W/allbins; for d in $W/bins/*/; do n=$(basename $d); for f in $d*.fa; do [ -e $f ] && ln $f "$W/allbins/$n@$(basename $f)"; done; done
# These crates carry fixes the container image does not have yet.
mkdir $T/src $T/bin; tar xzf $B/src/rustfix.tgz -C $T/src
for c in protalign-rs checkm2-rs orfcall-rs; do (cd $T/src/$c; cargo build --release --offline 2>&1 | tail -1; cp target/release/$c $T/bin/); done
tm checkm2 env PATH=$T/bin:$PATH CHECKM2_MODELS_DIR=$DB/checkm2 CHECKM2_DATA_DIR=$DB/checkm2 $T/bin/checkm2-rs predict -i $W/allbins -x fa -o $W/cm2 --database_path $DB/checkm2/uniref100.KO.pdbidx --gene-caller orfcall-rs -t $N --remove_intermediates --quiet
cp $W/cm2/quality_report.tsv $O/checkm2.tsv
awk -F'\t' 'NR>1{split($1,a,"@"); t[a[1]]++; if($2>=50&&$3<10)m[a[1]]++; if($2>90&&$3<5)h[a[1]]++}END{for(n in t)printf "@@ %-12s bins %d MQ+ %d HQ %d\n",n,t[n],m[n],h[n]}' $O/checkm2.tsv | sort

F=binette
tm gtdb $A gtdb-place-rs classify --db $DB/gtdb_r232.gtdb232 --genome-dir $W/bins/$F --out-dir $W/gtdb --extension fa --threads $N
tm kofam $A kofam-emapper-rs kofam --ko-list $KL --profiles $KP --faa $W/run/02_orfcall/proteins.faa --significant-only -o $W/kofam.tsv --threads $N
$A keggpath-rs merge --kofamscan $W/kofam.tsv -o $W/annotations.tsv
$A keggpath-rs map-bins --annotations $W/annotations.tsv --contig2bin $C/$F.tsv --gff $W/run/02_orfcall/genes.gff3 --outdir $W/per_mag --community $W/community.tsv --ko-table $W/ko_table.tsv --summary $W/mag_summary.tsv --threads $N
$A keggpath-rs modules --modules $B/src/kegg_modules.tsv --input $W/community.tsv --output $W/kegg_modules.tsv --decoder-out $W/kegg_decoder.tsv --threads $N
mkdir -p $W/bakta; for f in $W/bins/$F/*.fa; do n=$(basename $f .fa); $A bakta-annot-rs annotate -i $f -o $W/bakta/$n --prefix $n --locus-tag $n -t $N --skip-gbff --skip-fna -q; done

cp $W/depths.txt $W/kofam.tsv $W/community.tsv $W/ko_table.tsv $W/mag_summary.tsv $W/kegg_modules.tsv $W/kegg_decoder.tsv $W/run/pipeline_trace.json $W/run/02_orfcall/genes.gff3 $O/
cp $C/*.tsv $O/; cp $W/gtdb/*summary*.tsv $O/ || true; gzip -f $O/depths.txt $O/genes.gff3 $O/kofam.tsv $O/community.tsv
tar czf $O/bins.tar.gz -C $W bins bakta ours run/04_binners run/05_peel run/07_qc run/08_downstream
gzip -c $W/asm.fa > $O/assembly.fa.gz; touch $O/DONE; ls -la $O
