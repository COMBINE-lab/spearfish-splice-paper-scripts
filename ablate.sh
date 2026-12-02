#!/bin/bash
# ablate.sh [sets]: this work with one part of the method switched off at a time (SPEARFISH_ABLATE), on simulated
# human reads, without and with the annotation. Parts: l2 (positional level-2 table), sites (exons sought between
# splice sites), scan (short words and the approximate scan), ends (junctions past the outermost anchor), copy (the
# rule for a gene against its processed copy), pairs (seed pairs for noisy reads), repeats (the higher seed cap and
# the locus weight by distinct seeds for reads from repeats; also run on fly, where those rules came from), exons
# (with the annotation only: the introns of the annotation given as a list, one per line, so that no known exon is
# given; this is all that minimap2 takes from the same file), second (further chains at a place), cut (the lower
# limit for building a candidate when the best chain has few anchors), merge (the hits of the two seeding passes
# ranked together when the passes differ on the place), knownpairs (with the annotation only: the second look at a
# junction of two annotated sites that no annotated intron joins; also run with a fifth of the transcripts withheld,
# where novel.py scores the junctions absent from the reduced annotation), knownflank (with the annotation only:
# --known-site-flank-cost 0, so that a known site with a known neighbour costs nothing on a noisy read). "all" is the
# mapper as it is.
# Output: $W/ablate/<sp>.<set>.<part>.<ann>.{paf,time,eval.tsv} and $W/ablate/summary.tsv.
set -u; source "$(dirname "$0")/config.sh"; A=$W/ablate; mkdir -p $A; sets=${@:-ont95 ont90 hifi ns_cdna ns_drna}
# The introns of the annotation, each once: sequence, start, end, ".", 0, strand.
I=$W/ref/human/introns.bed
[ -s $I ] || awk -F'\t' -v OFS='\t' '$10>1{split($11,l,",");split($12,o,",");for(i=1;i<$10;i++)print $1,$2+o[i]+l[i],$2+o[i+1],".",0,$6}' \
  $W/ref/human/annotation.bed | sort -u -k1,1 -k2,2n -k3,3n -k6,6 > $I
for sp in human fly; do parts="all l2 sites scan ends copy pairs repeats second cut merge exons knownpairs knownflank"; [ $sp = fly ] && parts="all repeats second cut merge"
for set in $sets; do for part in $parts; do for ann in none full; do
  o=$A/$sp.$set.$part.$ann; [ -s $o.eval.tsv ] && continue
  { [ $part = exons ] || [ $part = knownpairs ] || [ $part = knownflank ]; } && [ $ann = none ] && continue
  rd=$W/reads/$sp.$set.fa; opt=""; [[ $set == *drna* ]] && opt="--preset ont-drna"
  [ $ann = full ] && opt="$opt -a $W/ref/$sp/annotation.bed"
  abl=$part; [ $part = all ] && abl=""
  [ $part = exons ] && { abl=""; opt=${opt/annotation.bed/introns.bed}; }
  [ $part = knownflank ] && { abl=""; opt="$opt --known-site-flank-cost 0"; }
  SPEARFISH_ABLATE=$abl /usr/bin/time -v -o $o.time $SF map-spliced $W/idx/$sp/sf.gidx $rd -t $T $opt --paf - > $o.paf 2> $o.log
  $PY $S/eval/eval_splice.py eval $W/truth/$sp.$set.gtruth.tsv $o.paf --label $part.$ann --tsv $o.eval.tsv > /dev/null
  rm -f $o.paf
done; done; done; done
# A fifth of the transcripts withheld from the annotation: junctions absent from it, with and without the second look.
for set in $sets; do for part in all knownpairs; do
  o=$A/human.$set.$part.held; [ -s $o.novel.txt ] && continue
  opt=""; [[ $set == *drna* ]] && opt="--preset ont-drna"; abl=$part; [ $part = all ] && abl=""
  SPEARFISH_ABLATE=$abl $SF map-spliced $W/idx/human/sf.gidx $W/reads/human.$set.fa -t $T $opt -a $W/ref/human/held80.bed --paf - > $o.paf 2> $o.log
  $PY $S/eval/novel.py $W/truth/human.$set.gtruth.tsv $W/ref/human/held80.bed $o.paf > $o.novel.txt; rm -f $o.paf
done; done
# The rule for a gene against its processed copy has no effect on simulated reads, which have no poly(A) tails. Its
# effect is measured on real cDNA reads, as sequenced and with the tails cut (tails.sh): spliced reads with the rule
# and without it.
for x in mouse.cdna_r10 mouse.cdna_r10t human.cdna_uhrr human.cdna_lb; do sp=${x%%.*}
  for part in all copy; do o=$A/$x.$part.none; [ -s $o.annot.txt ] && continue
    abl=$part; [ $part = all ] && abl=""
    SPEARFISH_ABLATE=$abl $SF map-spliced $W/idx/$sp/sf.gidx $W/reads/$x.fq -t $T --paf - > $o.paf 2> $o.log
    $PY $S/eval/annot.py $W/ref/$sp/annotation.bed $o.paf > $o.annot.txt; rm -f $o.paf
  done
done
# One table of everything: set, annotation, part, measure, value.
{ for f in $A/*.eval.tsv; do b=$(basename $f .eval.tsv); IFS=. read sp set part ann <<< "$b"; awk -F'\t' -v s=$sp.$set -v a=$ann -v p=$part '{print s"\t"a"\t"p"\t"$2"\t"$3}' $f; done
  for f in $A/*.novel.txt; do b=$(basename $f .novel.txt); IFS=. read sp set part ann <<< "$b"
    awk -v s=$sp.$set -v a=$ann -v p=$part '{print s"\t"a"\t"p"\tnovel_recall\t"$3; print s"\t"a"\t"p"\tnovel_precision\t"$5}' $f; done
  for f in $A/*.annot.txt; do b=$(basename $f .annot.txt); IFS=. read sp set part ann <<< "$b"
    awk -F'\t' -v s=$sp.$set -v a=$ann -v p=$part 'NR==1{for(i=2;i<=NF;i++) h[i]=$i; next} {for(i=2;i<=NF;i++) print s"\t"a"\t"p"\treal_"h[i]"\t"$i}' $f; done; } > $A/summary.tsv
