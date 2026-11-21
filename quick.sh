#!/bin/bash
# quick.sh: the first, quick pass over the main experiments (about 200k reads per set, 32 threads, one job at a time).
# Not the paper run: read sets are subsets and timings are single runs.
set -u; source "$(dirname "$0")/config.sh"
G=/scratch1/rob/genome-mapping
# read sets: the human simulated subsets and recent real sets used during development are linked in
for s in ont95 ont90 hifi; do ln -sf $G/reads/$s.fa $W/reads/human.$s.fa; ln -sf $G/truth/$s.gtruth.tsv $W/truth/human.$s.gtruth.tsv; done
ln -sf $G/recent/drna.fq $W/reads/human.drna.fq; ln -sf $G/recent/uhrr.fq $W/reads/human.cdna_uhrr.fq; ln -sf $G/recent/lb.fq $W/reads/human.cdna_lb.fq
sets=${SETS:-"human.ont95 human.ont90 human.hifi mouse.ont95 mouse.ont90 mouse.hifi human.drna human.cdna_uhrr human.cdna_lb human.pacbio"}
for x in $sets; do
  sp=${x%%.*}; set=${x#*.}
  [ -s $W/reads/$sp.$set.fa -o -s $W/reads/$sp.$set.fq ] || { echo "skip $x (no reads)"; continue; }
  for tool in sf mm2 bf; do for ann in none full held; do [ -s $W/out/$sp.$set.$tool.$ann.time ] || $S/run.sh $tool $sp $set $ann; done; done
  [ -s $W/out/$sp.$set.sfb.none.time ] || $S/run.sh sfb $sp $set none
  for ann in full held; do [ -s $W/out/$sp.$set.ultra.$ann.time ] || $S/run.sh ultra $sp $set $ann; done
done
echo QUICKDONE
