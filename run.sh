#!/bin/bash
# run.sh <tool> <species> <set> <ann>: map one read set with one tool and score it.
#   tool: sf (this work, exon blocks) | sfb (this work, base-level affine CIGAR) | mm2 | bf | ultra
#   set:  ont95 ont90 hifi ns_cdna ns_drna (simulated; truth known) | drna* cdna_* pacbio* (real)
#         (names with drna are direct RNA: sense-strand reads; hifi and pacbio* use the accurate-read presets)
#   ann:  none | full (annotation given) | held (annotation with a fifth of the transcripts withheld)
# Output: $W/out/<sp>.<set>.<tool>.<ann>.{paf,sam}, .time (GNU time -v), .eval.tsv
set -u; source "$(dirname "$0")/config.sh"; tool=$1; sp=$2; set=$3; ann=$4
R=$W/ref/$sp; I=$W/idx/$sp; o=$W/out/$sp.$set.$tool.$ann
rd=$W/reads/$sp.$set.fa; [ -s $rd ] || rd=$W/reads/$sp.$set.fq
case $set in hifi*|pacbio*) tech=hq;; *drna*) tech=drna;; *) tech=ont;; esac
case $ann in none) bed="";; full) bed=$R/annotation.bed;; held) bed=$R/held80.bed;; esac
tm="/usr/bin/time -v -o $o.time"
if [ -n "${EVAL_ONLY:-}" ]; then out=$o.paf; [ $tool = ultra ] && out=$o.sam; else
case $tool in
  sf|sfb)
    opt=""; [ $tech = drna ] && opt="--preset ont-drna"; [ -n "$bed" ] && opt="$opt -a $bed"; [ $tool = sfb ] && opt="$opt --base-level affine"
    $tm $SF map-spliced $I/sf.gidx $rd -t $T $opt --paf - > $o.paf 2> $o.log; out=$o.paf ;;
  mm2)
    case $tech in ont) p="-x splice"; ix=$I/mm2.splice.mmi;; hq) p="-x splice:hq"; ix=$I/mm2.hq.mmi;; drna) p="-x splice -uf -k14"; ix=$I/mm2.k14.mmi;; esac
    [ -n "$bed" ] && p="$p --junc-bed $bed"
    $tm $MM2 $p -c --secondary=no -t $T $ix $rd > $o.paf 2> $o.log; out=$o.paf ;;
  bf)
    case $tech in ont) p="-x splice"; ix=$I/bf.cdna.idx;; hq) p="-x splice:hq"; ix=$I/bf.cdna.idx;; drna) p="-x rna"; ix=$I/bf.rna.idx;; esac
    [ -n "$bed" ] && p="$p --junc-bed $bed"
    $tm $BF $p -c --secondary=no -t $T $ix $rd > $o.paf 2> $o.log; out=$o.paf ;;
  ultra)
    [ $ann = none ] && { echo "uLTRA needs an annotation"; exit 1; }
    a=annotation; [ $ann = held ] && a=held80
    m="--ont"; [ $tech = hq ] && m="--isoseq"
    rm -rf $o.ultra; mkdir -p $o.ultra
    PATH=$ULTRA_ENV/bin:$PATH $tm uLTRA align $R/genome.fa $rd $o.ultra/ --index $I/ultra.$a/ $m --t $T --prefix out > $o.log 2>&1
    mv $o.ultra/out.sam $o.sam 2>/dev/null; rm -rf $o.ultra; out=$o.sam ;;
esac
fi
l=$tool.$ann
if [ -s $W/truth/$sp.$set.gtruth.tsv ]; then
  $PY $S/eval/eval_splice.py eval $W/truth/$sp.$set.gtruth.tsv $out --label $l --tsv $o.eval.tsv > /dev/null
  [ $ann = held ] && $PY $S/eval/novel.py $W/truth/$sp.$set.gtruth.tsv $R/held80.bed $out > $o.novel.txt
else
  $PY $S/eval/annot.py $R/annotation.bed $out > $o.annot.txt
  [ $ann = held ] && $PY $S/eval/heldreal.py $R/annotation.bed $R/held80.bed $out > $o.heldreal.txt
fi
echo "$sp.$set.$l cpu $(grep 'User time' $o.time | awk '{print $NF}') wall $(grep Elapsed $o.time | awk '{print $NF}') rss $(grep Maximum $o.time | awk '{printf "%.1f", $NF/1e6}')GB"
