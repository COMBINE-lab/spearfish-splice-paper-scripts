#!/bin/bash
# fetch_zebrafish.sh: Danio rerio GRCz11 (Ensembl release 115): primary assembly and annotation, checksums
# verified (Ensembl's CHECKSUMS are `sum` values). The held-out species: downloaded and mapped only after the mapper was frozen.
set -eu; source "$(dirname "$0")/config.sh"; D=$W/ref/zebrafish; mkdir -p $D; cd $D
B=https://ftp.ensembl.org/pub/release-115
get() { [ -s $2 ] || { curl -fsSL --retry 3 -o $2.part $B/$1/$2 && mv $2.part $2; }; }
get fasta/danio_rerio/dna Danio_rerio.GRCz11.dna.primary_assembly.fa.gz
get gtf/danio_rerio Danio_rerio.GRCz11.115.gtf.gz
for d in fasta/danio_rerio/dna gtf/danio_rerio; do curl -fsSL --retry 3 $B/$d/CHECKSUMS; done > CHECKSUMS
for f in Danio_rerio.GRCz11.dna.primary_assembly.fa.gz Danio_rerio.GRCz11.115.gtf.gz; do
  [ "$(sum $f | awk '{print $1, $2}')" = "$(awk -v f=$f '$3==f{print $1, $2}' CHECKSUMS)" ] && echo "$f: OK" || { echo "$f: checksum differs"; exit 1; }
done
