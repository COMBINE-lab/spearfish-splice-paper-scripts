#!/bin/bash
# fetch_fly.sh: Drosophila melanogaster BDGP6.54 (Ensembl release 115): top-level genome and annotation, checksums
# verified (Ensembl's CHECKSUMS are `sum` values). The third species: no constant of the mapper was chosen on it.
set -eu; source "$(dirname "$0")/config.sh"; D=$W/ref/fly; mkdir -p $D; cd $D
B=https://ftp.ensembl.org/pub/release-115
get() { [ -s $2 ] || { curl -fsSL --retry 3 -o $2.part $B/$1/$2 && mv $2.part $2; }; }
get fasta/drosophila_melanogaster/dna Drosophila_melanogaster.BDGP6.54.dna.toplevel.fa.gz
get gtf/drosophila_melanogaster Drosophila_melanogaster.BDGP6.54.115.gtf.gz
for d in fasta/drosophila_melanogaster/dna gtf/drosophila_melanogaster; do curl -fsSL --retry 3 $B/$d/CHECKSUMS; done > CHECKSUMS
for f in Drosophila_melanogaster.BDGP6.54.dna.toplevel.fa.gz Drosophila_melanogaster.BDGP6.54.115.gtf.gz; do
  [ "$(sum $f | awk '{print $1, $2}')" = "$(awk -v f=$f '$3==f{print $1, $2}' CHECKSUMS)" ] && echo "$f: OK" || { echo "$f: checksum differs"; exit 1; }
done
