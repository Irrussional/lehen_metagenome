#!/bin/bash
# Coverage per contig on the reference of 01_union_reference.py, for rule (a). Reads, mapper and identity filter are
# those of the abundance mapping (trimmed mean 10-90). Run from the curation working folder.
set -euo pipefail
READS=${READS:?set READS to the folder of the read libraries}
THREADS=${THREADS:-12}
mkdir -p contig_cov
for S in 0003A 0012A 0026A 0031A; do
  [ -s contig_cov/$S.tsv ] && continue
  coverm contig --interleaved "$READS/JMF-2412-08-$S.interleave.fastq.gz" -r union_ref/union_ref.fa \
    --mapper minimap2-sr --min-read-percent-identity 0.95 --methods mean trimmed_mean covered_fraction \
    --trim-min 10 --trim-max 90 --threads "$THREADS" --output-file contig_cov/$S.tsv.part 2> contig_cov/$S.log
  mv contig_cov/$S.tsv.part contig_cov/$S.tsv
done
