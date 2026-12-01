#!/bin/bash
# zebrafish.sh: the held-out species, Danio rerio, first mapped after the mapper was frozen. Simulated reads (PBSIM3 and
# Trans-NanoSim with the human-trained models) and one experimental PacBio set, every tool with its defaults, as for
# human and mouse. No quantification and no timing.
# Run with W set as for full.sh, after fetch_zebrafish.sh. Every step skips what is done.
set -u; source "$(dirname "$0")/config.sh"; L=$W/logs; N=${N:-500000}; sp=zebrafish
$S/refs.sh $sp > $L/refs.$sp.out 2>&1
[ -s $W/truth/$sp.hifi.gtruth.tsv ] || $S/simulate.sh $sp $N ont95 ont90 hifi > $L/sim.$sp.out 2>&1
[ -s $W/truth/$sp.ns_drna.gtruth.tsv ] || $S/simulate_nanosim.sh sim $sp $N > $L/nanosim.$sp.out 2>&1
for set in ont95 ont90 hifi ns_cdna ns_drna pacbio; do
  [ -s $W/reads/$sp.$set.fa -o -s $W/reads/$sp.$set.fq ] || { echo "skip $sp.$set (no reads)"; continue; }
  for tool in sf mm2 bf; do for ann in none full held; do [ -s $W/out/$sp.$set.$tool.$ann.time ] || $S/run.sh $tool $sp $set $ann; done; done
  for ann in full held; do [ -s $W/out/$sp.$set.ultra.$ann.time ] || $S/run.sh ultra $sp $set $ann; done
done > $L/map.$sp.out 2>&1
echo ZEBRAFISHDONE
