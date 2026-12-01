#!/bin/bash
# refs.sh <human|mouse|fly|zebrafish|sgnex>: reference files in one layout, and every tool's index.
#   human: GRCh38 + GENCODE v50 (files already on this machine are linked);
#   mouse: GRCm39 primary assembly + GENCODE vM39 (downloaded by fetch_mouse.sh);
#   fly: BDGP6.54 + Ensembl release 115 annotation (downloaded by fetch_fly.sh);
#   zebrafish: GRCz11 primary assembly + Ensembl release 115 annotation (downloaded by fetch_zebrafish.sh);
#   sgnex: GRCh38 with spike-in sequences (SIRV-Set 4, ERCC, sequins), for the spike-in quantification.
set -u; source "$(dirname "$0")/config.sh"; sp=$1; R=$W/ref/$sp; mkdir -p $R $W/idx/$sp
G=/scratch1/rob/genome-mapping
if [ $sp = human ]; then
  ln -sf $G/ref/GRCh38.fa $R/genome.fa; ln -sf $G/ref/GRCh38.fa.fai $R/genome.fa.fai
  ln -sf $G/quant/gencode.v50.annotation.gtf $R/annotation.gtf
  ln -sf /scratch1/rob/recomb-2027-lcpmap/data/baseline/gencode_v50_transcripts.fa $R/transcripts.fa
elif [ $sp = sgnex ]; then
  # GRCh38 with the SIRV-Set 4, ERCC and sequin sequences, and their annotation (SG-NEx reference files)
  X=/scratch1/rob/recomb-2027-lcpmap/data/sgnex
  ln -sf $G/ref/sgnex.fa $R/genome.fa; ln -sf $G/ref/sgnex.fa.fai $R/genome.fa.fai
  ln -sf $X/hg38_sequins_SIRV_ERCCs_longSIRVs_v5_reformatted.gtf $R/annotation.gtf
  ln -sf $X/spikein_truth.tsv $R/spikein_truth.tsv
elif [ $sp = fly ]; then
  # BDGP6.54 from Ensembl (fetch_fly.sh); the transcript sequences are cut from the genome by the annotation
  [ -s $R/genome.fa ] || zcat $R/Drosophila_melanogaster.BDGP6.54.dna.toplevel.fa.gz | sed 's/ .*//' > $R/genome.fa
  [ -s $R/annotation.gtf ] || zcat $R/Drosophila_melanogaster.BDGP6.54.115.gtf.gz > $R/annotation.gtf
  [ -s $R/transcripts.fa ] || $PY $S/sim/gtf2fasta.py $R/genome.fa $R/annotation.gtf > $R/transcripts.fa
elif [ $sp = zebrafish ]; then
  # GRCz11 primary assembly from Ensembl (fetch_zebrafish.sh); transcript sequences cut from the genome
  [ -s $R/genome.fa ] || zcat $R/Danio_rerio.GRCz11.dna.primary_assembly.fa.gz | sed 's/ .*//' > $R/genome.fa
  [ -s $R/annotation.gtf ] || zcat $R/Danio_rerio.GRCz11.115.gtf.gz > $R/annotation.gtf
  [ -s $R/transcripts.fa ] || $PY $S/sim/gtf2fasta.py $R/genome.fa $R/annotation.gtf > $R/transcripts.fa
else
  [ -s $R/genome.fa ] || zcat $R/GRCm39.primary_assembly.genome.fa.gz | sed 's/ .*//' > $R/genome.fa
  [ -s $R/annotation.gtf ] || zcat $R/gencode.vM39.primary_assembly.annotation.gtf.gz > $R/annotation.gtf
  [ -s $R/transcripts.fa ] || zcat $R/gencode.vM39.transcripts.fa.gz > $R/transcripts.fa
fi
[ -s $R/genome.fa.fai ] || $SAMTOOLS faidx $R/genome.fa
# transcript models as BED12; and the same with a random fifth of the transcripts withheld (seed 7)
[ -s $R/annotation.bed ] || $PY $S/eval/gtf2bed12.py $R/annotation.gtf > $R/annotation.bed
[ -s $R/held80.bed ] || awk -F'\t' 'BEGIN{srand(7)} {if(!($4 in k)) k[$4]=rand(); if(k[$4]>=0.2) print}' $R/annotation.bed > $R/held80.bed
[ -s $R/held80.gtf ] || awk -F'\t' 'NR==FNR{split($4,a,"|"); keep[a[1]]=1; next} /^#/{next} $3=="gene"{print; next} {if(match($9,/transcript_id "[^"]+"/)){id=substr($9,RSTART+15,RLENGTH-16); if(id in keep) print}}' $R/held80.bed $R/annotation.gtf > $R/held80.gtf
I=$W/idx/$sp; L=$W/logs
tm() { /usr/bin/time -v -o $L/idx.$sp.$1.time "${@:2}"; }
[ -s $I/sf.gidx ]      || tm sf  $SF index --genome $R/genome.fa -o $I/sf.gidx -t $T > $L/idx.$sp.sf.log 2>&1
[ -s $I/mm2.splice.mmi ] || tm mm2 $MM2 -x splice -t $T -d $I/mm2.splice.mmi $R/genome.fa > $L/idx.$sp.mm2.log 2>&1
[ -s $I/mm2.hq.mmi ]   || tm mm2hq $MM2 -x splice:hq -t $T -d $I/mm2.hq.mmi $R/genome.fa > $L/idx.$sp.mm2hq.log 2>&1
[ -s $I/mm2.k14.mmi ]  || tm mm2k14 $MM2 -x splice -uf -k14 -t $T -d $I/mm2.k14.mmi $R/genome.fa > $L/idx.$sp.mm2k14.log 2>&1
[ -s $I/bf.rna.idx ]   || tm bfrna $BF -x rna -t $T -d $I/bf.rna.idx $R/genome.fa > $L/idx.$sp.bfrna.log 2>&1
[ -s $I/bf.cdna.idx ]  || tm bf  $BF -x cdna -t $T -d $I/bf.cdna.idx $R/genome.fa > $L/idx.$sp.bf.log 2>&1
for a in annotation held80; do
  [ -e $I/ultra.$a/.done ] || { mkdir -p $I/ultra.$a; PATH=$ULTRA_ENV/bin:$PATH tm ultra.$a uLTRA index $R/genome.fa $R/$a.gtf $I/ultra.$a/ > $L/idx.$sp.ultra.$a.log 2>&1 && touch $I/ultra.$a/.done; }
done
ls -la $I | awk '{print $5, $9}'
