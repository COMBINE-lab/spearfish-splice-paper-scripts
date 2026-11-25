#!/bin/bash
# fly.sh: the third species, Drosophila melanogaster, on which no constant of the mapper was chosen. Simulated reads
# only (PBSIM3 and Trans-NanoSim with the human-trained models), every tool with its defaults, as for human and mouse.
# Run with W set as for full.sh, after fetch_fly.sh. Every step skips what is done.
set -u; source "$(dirname "$0")/config.sh"; L=$W/logs; N=${N:-500000}; sp=fly
$S/refs.sh $sp > $L/refs.$sp.out 2>&1
[ -s $W/truth/$sp.hifi.gtruth.tsv ] || $S/simulate.sh $sp $N ont95 ont90 hifi > $L/sim.$sp.out 2>&1
[ -s $W/truth/$sp.ns_drna.gtruth.tsv ] || $S/simulate_nanosim.sh sim $sp $N > $L/nanosim.$sp.out 2>&1
for set in ont95 ont90 hifi ns_cdna ns_drna; do
  [ -s $W/reads/$sp.$set.fa ] || { echo "skip $sp.$set (no reads)"; continue; }
  for tool in sf mm2 bf; do for ann in none full held; do [ -s $W/out/$sp.$set.$tool.$ann.time ] || $S/run.sh $tool $sp $set $ann; done; done
  for ann in full held; do [ -s $W/out/$sp.$set.ultra.$ann.time ] || $S/run.sh ultra $sp $set $ann; done
  [ -s $W/quant/$sp.$set/eval.tsv ] || $S/quant.sh $sp $set > $L/quant.$sp.$set.out 2>&1
done > $L/map.$sp.out 2>&1
echo FLYDONE
