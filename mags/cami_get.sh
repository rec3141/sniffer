#!/bin/bash
# Download the CAMI 3 toy short-read set on a login node (compute nodes reach the server at only ~45 KB/s each).
U=https://s3.bi.denbi.de/swift/v1/cami3__human-gut-toy; cd /project/6043541/rec3141/sniffer/cami3 || exit 1; mkdir -p tar ref; export U
get() { o=$2/$(basename $1); [ -s $o ] && exit 0; curl -sSf --retry 5 -C - -o $o.part $U/$1 && mv $o.part $o || { echo "FAILED $1"; exit 1; }; }; export -f get
{ for f in source_genomes.tar.gz gsa_pooled_mapping.tsv.gz coverages.tar.gz taxonomic_profiles.tar.gz; do echo short/$f ref; done; echo sample_subject_mapping.tsv ref; for i in $(seq 0 19); do echo short/sample_${i}_reads.tar.gz tar; done; } | nice xargs -P 4 -L 1 bash -c 'get $0 $1' && echo ALL DOWNLOADED
