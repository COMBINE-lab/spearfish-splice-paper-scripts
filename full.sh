#!/bin/bash
# full.sh: the full suite, one job at a time, on an otherwise idle machine. Every step skips what is already done, so
# the script can be run again after an interruption. Run with W set to the suite's own work directory; references,
# indexes and tools are shared with the base work directory $BASE by links.
#   1 references and indexes      2 simulated reads (PBSIM3 and Trans-NanoSim, N reads per set)     3 real read sets
#   4 mapping and scoring: every tool, without annotation, with it, and with a fifth of the transcripts withheld
#   4b tail-cut control (tails.sh)
#   5 quantification (simulated sets; spike-ins)      6 base-level alignments      7 timing     8 tables
set -u; BASE=${BASE:-/scratch1/rob/splice-bench}; export W=${W:-$BASE/full}; N=${N:-500000}
mkdir -p $W/sim; for d in ref idx tools; do [ -e $W/$d ] || ln -s $BASE/$d $W/$d; done; [ -e $W/sim/nanosim ] || ln -s $BASE/sim/nanosim $W/sim/nanosim
source "$(dirname "$0")/config.sh"; L=$W/logs; G=/scratch1/rob/genome-mapping
say() { echo "[$(date '+%F %T')] $*"; }
# versions of everything, for the record
{ echo "date $(date -u +%FT%TZ)"; echo "spearfish $(git -C $(dirname $(dirname $(dirname $SF))) rev-parse HEAD) $(git -C $(dirname $(dirname $(dirname $SF))) status --porcelain | wc -l) uncommitted files"
  echo "scripts $(git -C $S rev-parse HEAD)"; echo "minimap2 $($MM2 --version)"; echo "bonefish $($BF --version 2>&1 | head -1)"
  echo "uLTRA $(PATH=$ULTRA_ENV/bin:$PATH uLTRA --version 2>&1 | tail -1)"; echo "oarfish $($OARFISH --version)"; echo "samtools $($SAMTOOLS --version | head -1)"
  echo "pbsim $($BENV/bin/pbsim --version 2>&1 | head -1)"; echo "threads $T; reads per simulated set $N"; echo "host $(nproc) cores, $(awk '/MemTotal/{printf "%.0f GB", $2/1e6}' /proc/meminfo)"; } > $W/results/versions.txt
say "1 references"; for sp in human mouse sgnex; do $S/refs.sh $sp > $L/refs.$sp.out 2>&1; done
say "2 simulation"
for sp in human mouse; do
  [ -s $W/truth/$sp.hifi.gtruth.tsv ] || $S/simulate.sh $sp $N ont95 ont90 hifi > $L/sim.$sp.out 2>&1
  [ -s $W/truth/$sp.ns_drna.gtruth.tsv ] || $S/simulate_nanosim.sh sim $sp $N > $L/nanosim.$sp.out 2>&1
done
say "3 real sets"   # recent chemistries; see README for accessions
ln -sf $G/recent/drna.fq $W/reads/human.drna.fq; ln -sf $G/recent/uhrr.fq $W/reads/human.cdna_uhrr.fq; ln -sf $G/recent/lb.fq $W/reads/human.cdna_lb.fq
ln -sf $G/recent/uhrr_all.fq $W/reads/sgnex.cdna_uhrr.fq; ln -sf $G/recent/lb.fq $W/reads/sgnex.cdna_lb.fq
MOUSE_REAL="mouse.cdna_r10 mouse.cdna_r10q mouse.drna004 mouse.drna004q mouse.drna004m mouse.pacbio mouse.pacbio_flnc"
for f in human.pacbio $MOUSE_REAL; do [ -s $BASE/reads/$f.fq ] && ln -sf $BASE/reads/$f.fq $W/reads/$f.fq; done
SIM="ont95 ont90 hifi ns_cdna ns_drna"
sets="$(for sp in human mouse; do for s in $SIM; do echo $sp.$s; done; done) human.drna human.cdna_uhrr human.cdna_lb human.pacbio $MOUSE_REAL"
say "4 mapping"
for x in $sets; do
  sp=${x%%.*}; set=${x#*.}
  [ -s $W/reads/$x.fa -o -s $W/reads/$x.fq ] || { say "skip $x (no reads)"; continue; }
  for tool in sf mm2 bf; do for ann in none full held; do [ -s $W/out/$x.$tool.$ann.time ] || $S/run.sh $tool $sp $set $ann; done; done
  [ -s $W/out/$x.sfb.none.time ] || $S/run.sh sfb $sp $set none
  for ann in full held; do [ -s $W/out/$x.ultra.$ann.time ] || $S/run.sh ultra $sp $set $ann; done
done > $L/map.out 2>&1
say "4b tail-cut control"   # one real cDNA set with the poly(A) tails cut, for the gene-against-processed-copy question
$S/tails.sh mouse cdna_r10 > $L/tails.out 2>&1
say "5 quantification"
for sp in human mouse; do for s in $SIM; do [ -s $W/quant/$sp.$s/eval.tsv ] || $S/quant.sh $sp $s > $L/quant.$sp.$s.out 2>&1; done; done
for s in cdna_uhrr cdna_lb; do [ -s $W/quant/sgnex.$s/eval.tsv ] || $S/quant.sh sgnex $s > $L/quant.sgnex.$s.out 2>&1; done
say "6 base level"
for x in $sets; do [ -s $W/out/$x.sfb.none.paf ] && { echo "== $x"; $S/baselevel.sh ${x%%.*} ${x#*.}; }; done > $L/baselevel.out 2>&1
say "7 timing"   # the first 100,000 reads of two simulated sets and two real sets: 1, 8 and 32 threads, three rounds;
                 # then one build of every index
for x in human.ont95 human.hifi; do
  [ -s $W/reads/$x.t100k.fa ] || awk '/^>/{n++} n>100000{exit} 1' $W/reads/$x.fa > $W/reads/$x.t100k.fa
  [ -s $W/timing/$x.t100k.tsv ] || $S/timing.sh ${x%%.*} ${x#*.}.t100k 3 1 8 32 > $L/timing.$x.out 2>&1
done
for x in human.cdna_lb human.pacbio; do
  [ -s $W/timing/$x.tsv ] || $S/timing.sh ${x%%.*} ${x#*.} 3 1 8 32 > $L/timing.$x.out 2>&1
done
[ -s $L/idx.mouse.sf.bytes ] || $S/idxtime.sh human mouse > $L/idxtime.out 2>&1
say "8 tables"; $S/collect.py $W; say FULLDONE
