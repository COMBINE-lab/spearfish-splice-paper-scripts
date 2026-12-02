#!/bin/bash
# simulate.sh <species> <n_reads> [sets: ont95 ont90 hifi]: PBSIM3 reads from the annotated transcripts, with genome truth.
# Abundances are log-normal (sigma 1.5, seed 11); only transcripts present in the annotation GTF are used, so every
# read has a genome truth. PBSIM3 segfaults at random in this mode, so the input goes in 16 chunks with retries.
# With PROFILE=<oarfish .quant of a real sample> and TAG=<name>, abundances are those of the sample, the work
# directory is $W/sim/<sp>.<TAG>, and the sets are named with the model first (ont95_<TAG>, hifi_<TAG>).
# Output: $W/reads/<sp>.<set>.fa, $W/truth/<sp>.<set>.gtruth.tsv, $W/truth/<sp>.<set>.counts.tsv (reads per transcript).
set -u; source "$(dirname "$0")/config.sh"; sp=$1; n=$2; shift 2; sets=${@:-ont95 ont90}
R=$W/ref/$sp; D=$W/sim/$sp${TAG:+.$TAG}; mkdir -p $D; export PATH=$BENV/bin:$PATH
if [ ! -s $D/input.transcript ]; then
  awk -F'\t' '$3=="transcript"' $R/annotation.gtf | grep -o 'transcript_id "[^"]*"' | cut -d'"' -f2 | sort -u > $D/ids.txt
  awk 'NR==FNR{k[$1]=1;next} /^>/{split(substr($0,2),f,"|"); p=(f[1] in k)} p' $D/ids.txt $R/transcripts.fa > $D/transcripts.fa
  $PY $S/sim/pbsim_input.py $D/transcripts.fa $n 11 $D/input.transcript $D/planned.tsv ${PROFILE:-}
  split -n l/16 -d --additional-suffix=.tx $D/input.transcript $D/c
fi
one() { # chunk set
  local c=$1 s=$2 p=$D/$(basename $1 .tx)_$2
  [ -s $p.maf.gz ] && return
  for try in 0 1 2 3 4; do
    rm -f $p.fastq $p.maf $p.fq.gz $p.maf.gz $p.bam
    case $s in
      ont95*) pbsim --strategy trans --method errhmm --errhmm $BENV/data/ERRHMM-ONT-HQ.model --transcript $c --accuracy-mean 0.95 --seed $((11 + 1000*try)) --prefix $p > $p.log 2>&1 ;;
      ont90*) pbsim --strategy trans --method errhmm --errhmm $BENV/data/ERRHMM-ONT-HQ.model --transcript $c --accuracy-mean 0.90 --seed $((11 + 1000*try)) --prefix $p > $p.log 2>&1 ;;
      hifi*)  pbsim --strategy trans --method qshmm --qshmm $BENV/data/QSHMM-RSII.model --transcript $c --pass-num 10 --seed $((11 + 1000*try)) --prefix $p > $p.log 2>&1 ;;
    esac
    [ $? = 0 ] && break
  done
  if [[ $s == hifi* ]]; then ccs $p.bam $p.ccs.fq.gz -j 4 --min-rq 0.99 >> $p.log 2>&1; rm -f $p.bam $p.bam.pbi; fi
  for f in $p.fastq $p.fq $p.maf; do [ -s $f ] && gzip -f $f; done
  [ -s $p.fastq.gz ] && mv $p.fastq.gz $p.fq.gz
  return 0
}
for s in $sets; do
  for c in $D/c??.tx; do one $c $s & done; wait
  pre=$(ls $D/c??.tx | sed "s/\.tx$/_$s/")
  $PY $S/sim/pbsim_reads.py $W/reads/$sp.$s.fa $pre
  $PY $S/sim/pbsim_truth.py $W/reads/$sp.$s.fa $D/$s.readtruth.tsv $pre
  $PY $S/eval/eval_splice.py truth $R/annotation.gtf $D/$s.readtruth.tsv $W/reads/$sp.$s.fa $W/truth/$sp.$s.gtruth.tsv
  { echo -e "transcript\tlength\treads\tweight"; grep '>' $W/reads/$sp.$s.fa | cut -d'|' -f2,5 | tr '|' '\t' | sort | uniq -c | awk '{print $2"\t"$3"\t"$1"\t0"}'; } > $W/truth/$sp.$s.counts.tsv
  echo "$sp.$s: $(grep -c '>' $W/reads/$sp.$s.fa) reads, $(wc -l < $W/truth/$sp.$s.gtruth.tsv) with genome truth"
done
