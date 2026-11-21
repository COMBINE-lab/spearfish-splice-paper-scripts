#!/bin/bash
# simulate_nanosim.sh train                       : fit Trans-NanoSim (v3.2.3) models to real human ONT reads
# simulate_nanosim.sh sim <species> <n> [sets]    : simulate <n> aligned reads per set (ns_cdna ns_drna), with genome truth
# simulate_nanosim.sh check <species> [sets]      : validate the truth and compare read statistics with the real reads
# Models (under $W/sim/nanosim): model_cdna_r10 from R10.4.1 PCR cDNA (uhrr.fq), model_drna004 from RNA004 direct RNA
# (drna.fq). Both are human; the mouse sets use them too. Abundances are those of the PBSIM3 set <sp>.ont95, so the
# two simulators are comparable. Only transcripts of the annotation GTF are simulated, so every read has a genome truth.
# Output: $W/reads/<sp>.<set>.fa, $W/truth/<sp>.<set>.gtruth.tsv, $W/truth/<sp>.<set>.counts.tsv.
set -eu; source "$(dirname "$0")/config.sh"
NENV=${NENV:-$W/tools/nanosim-env}   # micromamba create -p $NENV -c conda-forge -c bioconda nanosim=3.2.3 minimap2 samtools
N=$W/sim/nanosim; NT=${NT:-24}; SEED=${SEED:-11}; mkdir -p $N/ref
export PATH=$NENV/bin:$PATH MPLCONFIGDIR=$N/.mpl
REAL=/scratch1/rob/genome-mapping/recent
declare -A TRAIN=([cdna_r10]=$REAL/uhrr.fq [drna004]=$REAL/drna.fq) MODEL=([ns_cdna]=cdna_r10 [ns_drna]=drna004)

# Transcript FASTA with the versioned ID as the whole header (NanoSim splits names at '_' and blanks and cuts them
# at the first '.'). all = every transcript (training); annot = transcripts of the GTF (simulation).
refs() { # species
  local R=$W/ref/$1 o=$N/ref/$1
  [ -s $o.annot.fa ] && return
  awk '/^>/{split(substr($0,2),f,"|"); print ">" f[1]; next} 1' $R/transcripts.fa > $o.all.fa
  awk -F'\t' '$3=="transcript"' $R/annotation.gtf | grep -o 'transcript_id "[^"]*"' | cut -d'"' -f2 | sort -u > $o.ids
  awk 'NR==FNR{k[$1]=1;next} /^>/{p=(substr($0,2) in k)} p' $o.ids $o.all.fa > $o.annot.fa
}

case $1 in
train)
  refs human
  for m in cdna_r10 drna004; do
    M=$N/model_$m; [ -s $M/training_done ] && continue; mkdir -p $M
    # Alignment to transcriptome and genome (minimap2, NanoSim's own calls), then the length and error models; no
    # intron retention model. The homopolymer model (-hp) is fitted for direct RNA only: its piecewise regression
    # does not converge on the R10 cDNA reads, and read_analysis.py then stops with an error.
    hp=""; [ $m = drna004 ] && hp="-hp"
    { /usr/bin/time -v read_analysis.py transcriptome -i ${TRAIN[$m]} -rg $W/ref/human/genome.fa -rt $N/ref/human.all.fa \
        -o $M/training --no_intron_retention $hp -t $((NT / 2)) > $M/train.log 2>&1 && date > $M/training_done; } &
  done; wait ;;
sim)
  sp=$2; n=$3; shift 3; sets=${@:-ns_cdna ns_drna}; R=$W/ref/$sp; D=$N/$sp; mkdir -p $D
  refs $sp; [ -s $N/ref/$sp.annot.fa.fai ] || samtools faidx $N/ref/$sp.annot.fa
  # NanoSim 3.2.3 ignores --seed for the aligned reads: it reseeds before starting each worker, and Python reseeds
  # `random` again in every forked child. This copy seeds each worker from the seeded parent instead (three lines).
  # With it, a seed and a thread count give the same reads again. Nothing else is changed.
  [ -s $N/simulator_seeded.py ] || sed -E 's/^( +)np\.random\.seed\(\)$/\1np.random.seed(random.getrandbits(32))/
    s/^( +)random\.seed\(\)$/\1random.seed(random.getrandbits(64))/
    /^ +per=False, uracil=False\):$/a\    random.seed(int(np.random.randint(2 ** 31)))' $NENV/bin/simulator.py > $N/simulator_seeded.py
  # Expression profile (ID, count, TPM): the reads per transcript of the PBSIM3 set, annotated transcripts only.
  c=$W/truth/$sp.ont95.counts.tsv
  { if [ -s $c ]; then tail -n +2 $c | cut -f1,3; else grep '>' $W/reads/$sp.ont95.fa | cut -d'|' -f2 | sort | uniq -c | awk '{print $2"\t"$1}'; fi; } |
    awk -F'\t' 'NR==FNR{k[$1]=1;next} ($1 in k){id[++m]=$1; x[m]=$2; t+=$2} END{print "target_id\test_counts\ttpm"; for(i=1;i<=m;i++) printf "%s\t%d\t%.6f\n", id[i], x[i], 1e6*x[i]/t}' \
    $N/ref/$sp.ids - > $D/exp.tsv
  for s in $sets; do
    M=$N/model_${MODEL[$s]}/training; o=$D/$s
    # NanoSim would add "unaligned" reads (random sequence with errors) in the trained ratio; they have no truth and
    # are not wanted. Simulate from a view of the model whose aligned/unaligned ratio says 100% aligned.
    rm -rf $o.model; mkdir -p $o.model; ln -s ${M}_* $o.model/
    rm $o.model/training_reads_alignment_rate; echo -e "Aligned / Unaligned ratio:\t100%" > $o.model/training_reads_alignment_rate
    opt=""; [ $s = ns_drna ] && opt="-s 1"   # direct RNA: every read in the sense of its transcript
    # A read is a piece of a transcript with the trained errors, between random head and tail flanks. No intron
    # retention, no poly(A) tails, no homopolymer model (no effect in a pilot); bases are written as T.
    PYTHONPATH=$NENV/bin /usr/bin/time -v python $N/simulator_seeded.py transcriptome -rt $N/ref/$sp.annot.fa -e $D/exp.tsv \
      -c $o.model/training -o $o -n $n --seed $SEED --no_model_ir $opt -t $NT > $o.log 2>&1
    rm -f ${o}_aligned_error_profile ${o}_unaligned_reads.fasta   # per-error log (large) and the empty unaligned file
    # Rename the reads (r<i>|transcript|strand|0|length; flanks kept) and write the interval of each on its transcript.
    python $S/sim/nanosim_reads.py ${o}_aligned_reads.fasta $N/ref/$sp.annot.fa.fai $W/reads/$sp.$s.fa $o.readtruth.tsv $o.flanks.tsv
    $PY $S/eval/eval_splice.py truth $R/annotation.gtf $o.readtruth.tsv $W/reads/$sp.$s.fa $W/truth/$sp.$s.gtruth.tsv
    { echo -e "transcript\tlength\treads\tweight"; grep '>' $W/reads/$sp.$s.fa | cut -d'|' -f2,5 | tr '|' '\t' | sort | uniq -c | awk '{print $2"\t"$3"\t"$1"\t0"}'; } > $W/truth/$sp.$s.counts.tsv
    echo "$sp.$s: $(grep -c '>' $W/reads/$sp.$s.fa) reads, $(wc -l < $W/truth/$sp.$s.gtruth.tsv) with genome truth"
  done ;;
check)  # truth of 2000 reads per set, and read statistics of 20,000 reads per set next to the real reads
  sp=$2; shift 2; sets=${@:-ns_cdna ns_drna}; D=$N/$sp; C=$N/check; mkdir -p $C; refs $sp; cols=""
  [ -s $N/ref/$sp.all.mmi ] || minimap2 -x map-ont -t $NT -d $N/ref/$sp.all.mmi $N/ref/$sp.all.fa 2> /dev/null
  stat() { # label reads: sample, map to the species' transcriptome (all transcripts)
    $PY $S/sim/sample_reads.py $2 20000 $C/$1.20k.fa
    minimap2 -x map-ont -c -t $NT $N/ref/$sp.all.mmi $C/$1.20k.fa > $C/$1.20k.paf 2> /dev/null
    cols="$cols $1:$C/$1.20k.fa:$C/$1.20k.paf"
  }
  for s in $sets; do x=$C/$sp.$s
    # The stated transcript interval (reverse-complemented for '-' reads) against the read without its flanks:
    # the read should align to its own interval end to end. Then the genome blocks against the interval.
    python $S/sim/nanosim_check.py prep $W/reads/$sp.$s.fa $D/$s.readtruth.tsv $D/$s.flanks.tsv $N/ref/$sp.annot.fa 2000 $x
    minimap2 -x map-ont -c -t $NT $x.seg.fa $x.mid.fa > $x.paf 2> /dev/null
    echo "== $sp.$s"; python $S/sim/nanosim_check.py report $x $W/truth/$sp.$s.gtruth.tsv $W/ref/$sp/genome.fa
    [ $sp = human ] && stat real_${MODEL[$s]} ${TRAIN[${MODEL[$s]}]}
    stat $sp.$s $W/reads/$sp.$s.fa
  done
  python $S/sim/paf_realism.py $cols | tee $C/$sp.realism.tsv | column -t ;;
esac
