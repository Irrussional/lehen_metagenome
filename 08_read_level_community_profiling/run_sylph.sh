#!/bin/bash
set -euo pipefail
READS=${READS:?set READS}
GTDB_DB=${GTDB_DB:?set GTDB_DB}
GLOBDB_DB=${GLOBDB_DB:?set GLOBDB_DB}
GLOBDB_TAX=${GLOBDB_TAX:?set GLOBDB_TAX}
T=${THREADS:-16}
mkdir -p sketches gtdb_r226 globdb_r226
for S in 0003A 0012A 0026A 0031A; do
  [ -s sketches/$S.sylsp ] || sylph sketch -r "$READS/JMF-2412-08-$S.interleave.fastq.gz" -S $S -d sketches/ -t $T
done
sylph profile "$GTDB_DB" sketches/*.sylsp --estimate-unknown --read-seq-id 99.5 -t $T -o gtdb_r226/sylph_gtdb_r226_raw.tsv
sylph profile "$GLOBDB_DB" sketches/*.sylsp --estimate-unknown --read-seq-id 99.5 -t $T -o globdb_r226/sylph_globdb_r226_raw.tsv
sylph-tax taxprof gtdb_r226/sylph_gtdb_r226_raw.tsv -t GTDB_r226 -o gtdb_r226/taxprof_
sylph-tax taxprof globdb_r226/sylph_globdb_r226_raw.tsv -m "$GLOBDB_TAX" -o globdb_r226/taxprof_
