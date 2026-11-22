#!/bin/bash
# tails.sh <species> <set>: the tail-cut control for one real cDNA set. Cuts the poly(A) tails (and what follows them)
# from the reads, maps the cut reads with every tool as set <set>t, and reports, for the reads that this work places at
# a spliced gene and another tool at an unspliced locus elsewhere, where that tool places them once the tail is gone.
# Output: $W/results/tails.<sp>.<set>.txt
set -u; source "$(dirname "$0")/config.sh"; sp=$1; set=$2; x=$W/out/$sp.$set; y=$W/out/$sp.${set}t; res=$W/results/tails.$sp.$set.txt
[ -s $W/reads/$sp.${set}t.fq ] || $PY $S/eval/trimtails.py $W/reads/$sp.$set.fq $W/reads/$sp.${set}t.fq > $W/reads/$sp.${set}t.trim.txt
for ann in none full; do for tool in sf mm2 bf; do [ -s $y.$tool.$ann.time ] || $S/run.sh $tool $sp ${set}t $ann; done; done
{ echo "# trimming: $(cat $W/reads/$sp.${set}t.trim.txt)"
  for ann in none full; do echo "# annotation: $ann"
    $PY $S/eval/tails.py $x.sf.$ann.paf mm2=$x.mm2.$ann.paf,$y.mm2.$ann.paf bf=$x.bf.$ann.paf,$y.bf.$ann.paf sf=$x.sf.$ann.paf,$y.sf.$ann.paf
    echo "# annotated junctions, reads as sequenced and cut ($ann)"
    $PY $S/eval/annot.py $W/ref/$sp/annotation.bed $x.sf.$ann.paf $y.sf.$ann.paf $x.mm2.$ann.paf $y.mm2.$ann.paf $x.bf.$ann.paf $y.bf.$ann.paf
  done; } > $res; cat $res
