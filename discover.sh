#!/bin/bash
# discover.sh <species> <set> [tools...]: transcript discovery downstream of each mapper. Each tool maps the reads with
# the annotation from which a fifth of the transcripts was withheld (held80), with base-level alignments, into a sorted
# BAM. IsoQuant then builds transcript models from that BAM and the same reduced annotation, and eval/discover.py scores
# (--polya_requirement never: the simulated reads have no poly(A) tails.) eval/discover.py scores
# the models by exact intron chain against the withheld transcripts that the simulated reads come from.
# For species sgnex (real reads with spike-ins) the spike-in transcripts are removed from the annotation instead, IsoQuant
# runs with its defaults for reads with poly(A) tails, and eval/discover_spike.py scores the models on the spike-in contig.
# Output: $W/discover/<sp>.<set>.<tool>.{bam,iq/,eval.tsv}
set -u; source "$(dirname "$0")/config.sh"; sp=$1; set=$2; shift 2; tools=${@:-sf mm2 bf}
IQ=${IQ_ENV:-$W/tools/isoquant-env}/bin; R=$W/ref/$sp; I=$W/idx/$sp; D=$W/discover; mkdir -p $D
rd=$W/reads/$sp.$set.fa; [ -s $rd ] || rd=$W/reads/$sp.$set.fq
if [ $sp = sgnex ]; then   # real reads with spike-ins: the spike-in transcripts are taken out of the annotation
  gtf=$R/nospike.gtf; bed=$R/nospike.bed; polya=""
  # (rebuilt from the exon lines: this annotation has one transcript line per exon, which IsoQuant refuses)
  [ -s $gtf ] || $PY $S/eval/cleangtf.py $R/annotation.gtf $gtf SIRVomeERCCome
  [ -s $bed ] || awk -F'\t' '$1 != "SIRVomeERCCome"' $R/annotation.bed > $bed
else gtf=$R/held80.gtf; bed=$R/held80.bed; polya="--polya_requirement never"; fi
case $set in hifi*|pacbio*) tech=hq; dt=pacbio_ccs;; *drna*) tech=drna; dt=nanopore;; *) tech=ont; dt=nanopore;; esac
for tool in $tools; do o=$D/$sp.$set.$tool
  if [ ! -s $o.bam.bai ]; then
    case $tool in
      sf) opt=""; [ $tech = drna ] && opt="--preset ont-drna"
        $SF map-spliced $I/sf.gidx $rd -t $T $opt -a $bed --base-level affine --no-unmapped --bam $o.u.bam 2> $o.map.log ;;
      mm2) case $tech in ont) p="-x splice"; ix=$I/mm2.splice.mmi;; hq) p="-x splice:hq"; ix=$I/mm2.hq.mmi;; drna) p="-x splice -uf -k14"; ix=$I/mm2.k14.mmi;; esac
        $MM2 $p -a --secondary=no --junc-bed $bed -t $T $ix $rd 2> $o.map.log | $SAMTOOLS view -b -F 4 -o $o.u.bam - ;;
      bf) case $tech in ont) p="-x splice"; ix=$I/bf.cdna.idx;; hq) p="-x splice:hq"; ix=$I/bf.cdna.idx;; drna) p="-x rna"; ix=$I/bf.rna.idx;; esac
        $BF $p -a --secondary=no --junc-bed $bed -t $T $ix $rd 2> $o.map.log | $SAMTOOLS view -b -F 4 -o $o.u.bam - ;;
    esac
    $SAMTOOLS sort -@ 8 -m 2G -o $o.bam $o.u.bam 2>> $o.map.log && $SAMTOOLS index $o.bam && rm -f $o.u.bam
  fi
  if [ ! -s $o.iq/OUT/OUT.transcript_models.gtf ]; then
    rm -rf $o.iq
    PATH=$IQ:$PATH /usr/bin/time -v -o $o.iq.time $IQ/python $IQ/isoquant.py --reference $R/genome.fa --genedb $gtf --complete_genedb --bam $o.bam \
      --data_type $dt $polya -o $o.iq -t $T --no_gzip > $o.iq.log 2>&1
  fi
  if [ $sp = sgnex ]; then $PY $S/eval/discover_spike.py $R/annotation.gtf SIRVomeERCCome $o.iq/OUT/OUT.transcript_models.gtf --label $sp.$set.$tool --tsv $o.eval.tsv
  else $PY $S/eval/discover.py $R/annotation.gtf $gtf $rd $o.iq/OUT/OUT.transcript_models.gtf --label $sp.$set.$tool --tsv $o.eval.tsv; fi
done
