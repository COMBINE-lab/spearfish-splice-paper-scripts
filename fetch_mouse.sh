#!/bin/bash
# fetch_mouse.sh: GRCm39 primary assembly, GENCODE vM39 annotation of it, and the transcript sequences (checksums verified).
set -eu; source "$(dirname "$0")/config.sh"; D=$W/ref/mouse; mkdir -p $D; cd $D
B=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M39
for f in GRCm39.primary_assembly.genome.fa.gz gencode.vM39.primary_assembly.annotation.gtf.gz gencode.vM39.transcripts.fa.gz MD5SUMS; do
  [ -s $f ] || { curl -fsSL --retry 3 -o $f.part $B/$f && mv $f.part $f; }
done
grep -E " (GRCm39.primary_assembly.genome.fa.gz|gencode.vM39.primary_assembly.annotation.gtf.gz|gencode.vM39.transcripts.fa.gz)$" MD5SUMS | md5sum -c -
