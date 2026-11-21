#!/bin/bash
# baselevel.sh <species> <set>: the base-level alignments of this work (sfb) next to minimap2's: indel runs by length,
# total affine score, and edits per aligned base (from cg and NM of the primary records).
set -u; source "$(dirname "$0")/config.sh"; sp=$1; set=$2
for t in sfb.none mm2.none bf.none; do f=$W/out/$sp.$set.$t.paf; [ -s $f ] || continue
  $PY $S/eval/runs.py $f; $PY $S/eval/affscore.py $f; $PY $S/eval/editrate.py $f
done
