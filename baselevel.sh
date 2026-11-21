#!/bin/bash
# baselevel.sh <species> <set>: the base-level alignments of this work (sfb) next to minimap2's: indel runs by length,
# total affine score, and edits per aligned base (from cg and NM of the primary records).
set -u; source "$(dirname "$0")/config.sh"; sp=$1; set=$2
for t in sfb.none mm2.none bf.none; do f=$W/out/$sp.$set.$t.paf; [ -s $f ] || continue
  $PY $S/eval/runs.py $f; $PY $S/eval/affscore.py $f
  awk -F'\t' -v t=$t '{nm=""; for(i=13;i<=NF;i++) if($i ~ /^NM:i:/) nm=substr($i,6); if(nm!=""){e+=nm; b+=$11}} END{printf "%s edits per 100 aligned columns %.3f\n", t, 100*e/b}' $f
done
