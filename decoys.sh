#!/bin/bash
# decoys.sh make | map [sets] | quant: reads that do not come from the genome, and what each mapper does with them.
# The accuracy sets hold only reads with a genome truth (simulate_nanosim.sh drops NanoSim's "unaligned" reads), so a
# mapper that placed every read would look no worse there. Decoy sets, 100,000 reads each, mapped to the human genome:
#   un_cdna, un_drna  NanoSim "unaligned" reads of the two trained models: a transcript piece with ~60% of its
#                     positions hit by an error. Real R10 cDNA runs have more such reads than aligned ones.
#   rev_cdna, rev_drna, rev_pacbio  real human reads reversed (not complemented): real lengths, base composition,
#                     homopolymers, tails and simple repeats, but no homology
#   rand              uniform random bases, lengths of the simulated ONT 95% reads
#   fly               simulated D. melanogaster ONT 95% reads: another species, some true homology (conserved genes)
# Output: $W/decoy/<set>.<tool>.<ann>.paf, $W/decoy/summary.tsv; quant: the NanoSim cDNA set with un_cdna reads mixed in.
set -u; source "$(dirname "$0")/config.sh"; D=$W/decoy; R=$W/ref/human; I=$W/idx/human; N=$W/sim/nanosim; mkdir -p $D
NENV=${NENV:-$W/tools/nanosim-env}; n=${NDECOY:-100000}
case $1 in
make)
  for m in cdna_r10:un_cdna drna004:un_drna; do s=${m#*:}; M=$N/model_${m%:*}/training; o=$D/$s.sim
    [ -s $W/reads/human.$s.fa ] && continue
    rm -rf $o.model; mkdir -p $o.model; ln -s ${M}_* $o.model/; rm $o.model/training_reads_alignment_rate
    echo -e "Aligned / Unaligned ratio:\t0.001" > $o.model/training_reads_alignment_rate
    PATH=$NENV/bin:$PATH PYTHONPATH=$NENV/bin MPLCONFIGDIR=$N/.mpl python $N/simulator_seeded.py transcriptome -rt $N/ref/human.annot.fa -e $N/human/exp.tsv \
      -c $o.model/training -o $o -n $n --seed 23 --no_model_ir -t 24 > $o.log 2>&1
    awk -v s=$s '/^>/{print ">" s (++i); next} {print}' ${o}_unaligned_reads.fasta > $W/reads/human.$s.fa
    rm -f ${o}_aligned_reads.fasta ${o}_aligned_error_profile ${o}_unaligned_reads.fasta
  done
  $PY - $W $n <<'P'
import sys, random
W, n = sys.argv[1], int(sys.argv[2]); random.seed(5)
def reads(p, fq):
    with open(p) as f:
        while True:
            h = f.readline()
            if not h: return
            s = f.readline().strip()
            if fq: f.readline(); f.readline()
            yield s
for src, name, fq in [("human.cdna_uhrr.fq", "rev_cdna", 1), ("human.drna.fq", "rev_drna", 1), ("human.pacbio.fq", "rev_pacbio", 1)]:
    with open(f"{W}/reads/human.{name}.fa", "w") as o:
        for i, s in enumerate(reads(f"{W}/reads/{src}", fq)):
            if i >= n: break
            o.write(f">{name}{i+1}\n{s[::-1]}\n")
with open(f"{W}/reads/human.rand.fa", "w") as o:
    for i, s in enumerate(reads(f"{W}/reads/human.ont95.fa", 0)):
        if i >= n: break
        o.write(f">rand{i+1}\n{''.join(random.choices('ACGT', k=len(s)))}\n")
with open(f"{W}/reads/human.fly.fa", "w") as o:
    for i, s in enumerate(reads(f"{W}/reads/fly.ont95.fa", 0)):
        if i >= n: break
        o.write(f">fly{i+1}\n{s}\n")
P
  for s in un_cdna un_drna rev_cdna rev_drna rev_pacbio rand fly; do echo "$s $(grep -c '>' $W/reads/human.$s.fa) reads"; done ;;
map)
  shift; for s in ${@:-un_cdna un_drna rev_cdna rev_drna rev_pacbio rand fly}; do rd=$W/reads/human.$s.fa
    case $s in *pacbio*) tech=hq;; *drna*) tech=drna;; *) tech=ont;; esac
    for ann in none full; do bed=""; [ $ann = full ] && bed=$R/annotation.bed; o=$D/$s
      opt=""; [ $tech = drna ] && opt="--preset ont-drna"
      [ -e $o.sf.$ann.paf.done ] || { $SF map-spliced $I/sf.gidx $rd -t $T $opt ${bed:+-a $bed} --paf - > $o.sf.$ann.paf 2> $o.sf.$ann.log && touch $o.sf.$ann.paf.done; }
      case $tech in ont) p="-x splice"; ix=$I/mm2.splice.mmi; bp="-x splice"; bx=$I/bf.cdna.idx;; hq) p="-x splice:hq"; ix=$I/mm2.hq.mmi; bp="-x splice:hq"; bx=$I/bf.cdna.idx;;
                    drna) p="-x splice -uf -k14"; ix=$I/mm2.k14.mmi; bp="-x rna"; bx=$I/bf.rna.idx;; esac
      [ -e $o.mm2.$ann.paf.done ] || { $MM2 $p ${bed:+--junc-bed $bed} -c --secondary=no -t $T $ix $rd > $o.mm2.$ann.paf 2> $o.mm2.$ann.log && touch $o.mm2.$ann.paf.done; }
      [ -e $o.bf.$ann.paf.done ] || { $BF $bp ${bed:+--junc-bed $bed} -c --secondary=no -t $T $bx $rd > $o.bf.$ann.paf 2> $o.bf.$ann.log && touch $o.bf.$ann.paf.done; }
    done
  done
  $PY $S/eval/decoys.py $D $W/reads | tee $D/summary.tsv ;;
esac
