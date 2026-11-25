#!/bin/bash
# idxtime.sh <species>...: time and size of each tool's index, built again into a scratch directory (the indexes in
# use stay as they are). One build each, $T threads, on an otherwise idle machine. Output: $W/logs/idx.<sp>.<tool>.time
# (GNU time -v) and .bytes, which collect.py puts in the index table. ONLY="sf" rebuilds the named tools alone.
set -u; source "$(dirname "$0")/config.sh"; L=$W/logs
for sp in "$@"; do
  R=$W/ref/$sp; X=$W/idxtime.$sp; rm -rf $X; mkdir -p $X/ultra
  tm() { [ -z "${ONLY:-}" ] || [[ " $ONLY " == *" $1 "* ]] || return 0; /usr/bin/time -v -o $L/idx.$sp.$1.time "${@:3}" > $X/$1.log 2>&1; du -sb $2 | cut -f1 > $L/idx.$sp.$1.bytes; }
  cat $R/genome.fa > /dev/null
  tm sf    $X/sf.gidx  $SF index --genome $R/genome.fa -o $X/sf.gidx -t $T
  tm mm2   $X/mm2.mmi  $MM2 -x splice -t $T -d $X/mm2.mmi $R/genome.fa
  tm mm2hq $X/mm2hq.mmi $MM2 -x splice:hq -t $T -d $X/mm2hq.mmi $R/genome.fa
  tm bf    $X/bf.idx   $BF -x cdna -t $T -d $X/bf.idx $R/genome.fa
  PATH=$ULTRA_ENV/bin:$PATH tm ultra.annotation $X/ultra uLTRA index $R/genome.fa $R/annotation.gtf $X/ultra/
  rm -rf $X
done
