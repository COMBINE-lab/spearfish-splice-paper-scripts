# Paths and tools of the spliced-mapping benchmark. Source it; every script does.
# W holds all data and outputs (never the scripts); override any of these from the environment.
S=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
W=${W:-/scratch1/rob/splice-bench}
T=${T:-32}
BENV=${BENV:-/scratch1/rob/recomb-2027-lcpmap/data/envs/bench}      # pbsim3, ccs, minimap2, samtools, python, k8/paftools
PY=$BENV/bin/python
MM2=$BENV/bin/minimap2
SAMTOOLS=$BENV/bin/samtools
SF=${SF:-/scratch1/rob/spearfish-genome/target/release/spearfish}   # spearfish (index --genome, map-spliced)
BF=${BF:-/scratch1/rob/genome-mapping/baselines/bonefish-src/target/release/bonefish}
ULTRA_ENV=${ULTRA_ENV:-$W/tools/ultra-env}
OARFISH=${OARFISH:-/scratch1/rob/recomb-2027-lcpmap/data/bench/freeze_v031/oarfish}
mkdir -p $W/{ref,idx,reads,truth,out,results,logs}
# Reference files per species: $W/ref/<sp>/{genome.fa,annotation.gtf,annotation.bed,held80.bed,held80.gtf,transcripts.fa}
