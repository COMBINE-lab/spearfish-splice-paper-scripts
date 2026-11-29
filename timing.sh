#!/bin/bash
# timing.sh <species> <set> [rounds] [threads...]: repeated, interleaved timing of the mapping step alone (output
# discarded), each tool in turn within a round so that drift of the machine falls on all alike. Without annotation
# and with it (uLTRA: with only). sf = exon blocks as PAF, sfs = the same with --sensitive, sfb = base-level alignment as PAF, sfbam = exon blocks written
# to a BAM file (the one row that includes writing output). ONLY="sf sfb" times those tools alone. Run on an otherwise idle machine. Output: $W/timing/<sp>.<set>.tsv
# (tool, annotation, threads, round, wall s, CPU s, peak GB).
set -u; source "$(dirname "$0")/config.sh"; sp=$1; set=$2; rounds=${3:-3}; shift 3 2>/dev/null; threads=${@:-1 8 32}
R=$W/ref/$sp; I=$W/idx/$sp; D=$W/timing; mkdir -p $D; out=$D/$sp.$set.tsv
rd=$W/reads/$sp.$set.fa; [ -s $rd ] || rd=$W/reads/$sp.$set.fq
case $set in hifi*|pacbio*) p="-x splice:hq"; ix=$I/mm2.hq.mmi; um="--isoseq";; *) p="-x splice"; ix=$I/mm2.splice.mmi; um="--ont";; esac
[ -s $out ] || echo -e "tool\tann\tthreads\tround\twall_s\tcpu_s\tpeak_gb" > $out
want() { [ -z "${ONLY:-}" ] || [[ " $ONLY " == *" $1 "* ]]; }
rec() { awk -v a="$1" '/Elapsed/{n=split($NF,t,":"); w=(n==3)?t[1]*3600+t[2]*60+t[3]:t[1]*60+t[2]} /User time/{u=$NF} /System time/{s=$NF} /Maximum resident/{m=$NF/1e6} END{printf "%s\t%.1f\t%.1f\t%.1f\n", a, w, u+s, m}' $D/t.time >> $out; }
for t in $threads; do for r in $(seq $rounds); do for ann in none full; do
  j=""; [ $ann = full ] && j=$R/annotation.bed
  want sf && { /usr/bin/time -v -o $D/t.time $SF map-spliced $I/sf.gidx $rd -t $t --paf - ${j:+-a $j} > /dev/null 2>&1; rec "sf\t$ann\t$t\t$r"; }
  want sfs && { /usr/bin/time -v -o $D/t.time $SF map-spliced $I/sf.gidx $rd -t $t --sensitive --paf - ${j:+-a $j} > /dev/null 2>&1; rec "sfs\t$ann\t$t\t$r"; }
  want sfb && { /usr/bin/time -v -o $D/t.time $SF map-spliced $I/sf.gidx $rd -t $t --paf - --base-level affine ${j:+-a $j} > /dev/null 2>&1; rec "sfb\t$ann\t$t\t$r"; }
  want sfbam && { /usr/bin/time -v -o $D/t.time $SF map-spliced $I/sf.gidx $rd -t $t --bam $D/t.bam ${j:+-a $j} > /dev/null 2>&1; rec "sfbam\t$ann\t$t\t$r"; rm -f $D/t.bam; }
  want bf && { /usr/bin/time -v -o $D/t.time $BF $p -c --secondary=no ${j:+--junc-bed $j} -t $t $I/bf.cdna.idx $rd > /dev/null 2>&1; rec "bf\t$ann\t$t\t$r"; }
  want mm2 && { /usr/bin/time -v -o $D/t.time $MM2 $p -c --secondary=no ${j:+--junc-bed $j} -t $t $ix $rd > /dev/null 2>&1; rec "mm2\t$ann\t$t\t$r"; }
  if want ultra && [ $ann = full ] && [ $t != 1 ]; then  # (uLTRA writes its output to a directory; it is removed)
    rm -rf $D/u; mkdir -p $D/u; PATH=$ULTRA_ENV/bin:$PATH /usr/bin/time -v -o $D/t.time uLTRA align $R/genome.fa $rd $D/u/ --index $I/ultra.annotation/ $um --t $t --prefix out > /dev/null 2>&1; rec "ultra\t$ann\t$t\t$r"; rm -rf $D/u
  fi
done; done; done
