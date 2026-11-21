#!/bin/bash
# quant.sh <species> <set> [tools...]: quantification downstream of each mapper. Genome alignments with secondaries
# go through the same oarfish projection (genome mode, the annotation's transcripts) and are scored against the
# simulated reads per transcript. Variants: without and with the annotation given to the mapper (uLTRA: with only).
set -u; source "$(dirname "$0")/config.sh"; sp=$1; set=$2; shift 2; tools=${@:-sf mm2 bf ultra}
R=$W/ref/$sp; I=$W/idx/$sp; Q=$W/quant/$sp.$set; mkdir -p $Q
rd=$W/reads/$sp.$set.fa; truth=$W/truth/$sp.$set.counts.tsv
[ -s $truth ] || { echo -e "transcript\tlength\treads\tweight"; grep '>' $rd | cut -d'|' -f2,5 | tr '|' '\t' | sort | uniq -c | awk '{print $2"\t"$3"\t"$1"\t0"}'; } > $truth
case $set in hifi) p="-x splice:hq"; ix=$I/mm2.hq.mmi; um="--isoseq";; *) p="-x splice"; ix=$I/mm2.splice.mmi; um="--ont";; esac
for tool in $tools; do for ann in none full; do
  o=$Q/$tool.$ann; [ -s $o.quant ] && continue; [ $tool = ultra -a $ann = none ] && continue
  j=""; [ $ann = full ] && j=$R/annotation.bed
  case $tool in
    sf)  /usr/bin/time -v -o $o.time $GMAP map $I/sf.gidx $rd --threads $T --bam --secondary ${j:+--junctions $j} > $o.bam 2> $o.log ;;
    mm2) /usr/bin/time -v -o $o.time $MM2 -a $p ${j:+--junc-bed $j} -t $T $ix $rd 2> $o.log | $SAMTOOLS view -b -@8 -o $o.bam - ;;
    bf)  /usr/bin/time -v -o $o.time $BF -a $p ${j:+--junc-bed $j} -t $T $I/bf.cdna.idx $rd 2> $o.log | $SAMTOOLS view -b -@8 -o $o.bam - ;;
    ultra) rm -rf $o.d; mkdir -p $o.d; PATH=$ULTRA_ENV/bin:$PATH /usr/bin/time -v -o $o.time uLTRA align $R/genome.fa $rd $o.d/ --index $I/ultra.annotation/ $um --t $T --prefix out > $o.log 2>&1
           $SAMTOOLS view -b -@8 -o $o.bam $o.d/out.sam; rm -rf $o.d ;;
  esac
  $OARFISH --genome-alignments $o.bam --annotation $R/annotation.gtf --genome-fasta $R/genome.fa -o $o -j $T > $o.quant.log 2>&1
  rm -f $o.bam $o.ambig_info.tsv
done; done
args=(); for f in $Q/*.quant; do args+=("$(basename $f .quant)=$f"); done
awk 'NR==FNR{g[$1]=1;next} FNR==1||($1 in g)' $(ls $Q/*.quant | head -1) $truth > $Q/truth.tsv
$PY -I $S/sim/eval_quant.py $Q/truth.tsv "${args[@]}" | tee $Q/eval.tsv
