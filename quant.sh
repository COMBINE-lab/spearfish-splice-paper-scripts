#!/bin/bash
# quant.sh <species> <set> [tools...]: quantification downstream of each mapper. Genome alignments go through the same
# oarfish projection (genome mode, the annotation's transcripts). Variants per tool: without and with the annotation
# given to the mapper (uLTRA: with only), each with all reported alignments and with primary alignments only (.p).
# Scored against the simulated reads per transcript; for species sgnex, against the spike-in concentrations.
set -u; source "$(dirname "$0")/config.sh"; sp=$1; set=$2; shift 2; tools=${@:-sf mm2 bf ultra}
R=$W/ref/$sp; I=$W/idx/$sp; Q=$W/quant/$sp.$set; mkdir -p $Q
rd=$W/reads/$sp.$set.fa; [ -s $rd ] || rd=$W/reads/$sp.$set.fq
case $set in hifi*|pacbio*) p="-x splice:hq"; ix=$I/mm2.hq.mmi; um="--isoseq";; *) p="-x splice"; ix=$I/mm2.splice.mmi; um="--ont";; esac
of() { $OARFISH --genome-alignments $1.bam --annotation $R/annotation.gtf --genome-fasta $R/genome.fa -o $1 -j $T > $1.quant.log 2>&1; rm -f $1.ambig_info.tsv; }
for tool in $tools; do for ann in none full; do
  o=$Q/$tool.$ann; [ -s $o.quant ] && continue; [ $tool = ultra -a $ann = none ] && continue
  j=""; [ $ann = full ] && j=$R/annotation.bed
  case $tool in
    sf)  /usr/bin/time -v -o $o.time $SF map-spliced $I/sf.gidx $rd -t $T --bam - --secondary 4 --no-qualities --no-unmapped ${j:+-a $j} > $o.bam 2> $o.log ;;
    mm2) /usr/bin/time -v -o $o.time $MM2 -a $p ${j:+--junc-bed $j} -t $T $ix $rd 2> $o.log | $SAMTOOLS view -b -@8 -o $o.bam - ;;
    bf)  /usr/bin/time -v -o $o.time $BF -a $p ${j:+--junc-bed $j} -t $T $I/bf.cdna.idx $rd 2> $o.log | $SAMTOOLS view -b -@8 -o $o.bam - ;;
    ultra) # the alignments of run.sh when they exist (the same command), else aligned here
      if [ -s $W/out/$sp.$set.ultra.full.sam ]; then $SAMTOOLS view -b -@8 -o $o.bam $W/out/$sp.$set.ultra.full.sam
      else rm -rf $o.d; mkdir -p $o.d; PATH=$ULTRA_ENV/bin:$PATH /usr/bin/time -v -o $o.time uLTRA align $R/genome.fa $rd $o.d/ --index $I/ultra.annotation/ $um --t $T --prefix out > $o.log 2>&1
           $SAMTOOLS view -b -@8 -o $o.bam $o.d/out.sam; rm -rf $o.d; fi ;;
  esac
  of $o
  if [ $tool != ultra ]; then $SAMTOOLS view -b -F 256 -@8 -o $o.p.bam $o.bam; of $o.p; rm -f $o.p.bam; fi
  rm -f $o.bam
done; done
args=(); for f in $Q/*.quant; do args+=("$(basename $f .quant)=$f"); done
if [ $sp = sgnex ]; then
  $PY -I $S/sim/eval_spikein.py $R/spikein_truth.tsv sirv4_isoform,sirv4_ercc,sirv4_long "${args[@]}" | tee $Q/eval.tsv
else
  truth=$W/truth/$sp.$set.counts.tsv
  [ -s $truth ] || { echo -e "transcript\tlength\treads\tweight"; grep '>' $rd | cut -d'|' -f2,5 | tr '|' '\t' | sort | uniq -c | awk '{print $2"\t"$3"\t"$1"\t0"}'; } > $truth
  awk 'NR==FNR{g[$1]=1;next} FNR==1||($1 in g)' $(ls $Q/*.quant | head -1) $truth > $Q/truth.tsv
  $PY -I $S/sim/eval_quant.py $Q/truth.tsv "${args[@]}" | tee $Q/eval.tsv
  # the same against every annotated transcript, with those no read was simulated from at zero
  $PY -I $S/sim/eval_quant_full.py $(ls $Q/*.quant | head -1) $truth "${args[@]}" > $Q/eval_full.tsv
fi
