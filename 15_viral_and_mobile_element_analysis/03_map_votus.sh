#!/bin/bash
set -e
R=${LEHEN_STORE:-.}/sequencing/JMF-2412-08_metagenome_LESP/clean_reads
O=${LEHEN_ROOT:-.}/3_AZA_Final/20_virome/coverm
echo "START $(date)"; echo "tools: $(which minimap2) | $(which samtools) | $(which coverm)"
coverm contig \
  --interleaved "$R/JMF-2412-08-0003A.interleave.fastq.gz" "$R/JMF-2412-08-0012A.interleave.fastq.gz" "$R/JMF-2412-08-0026A.interleave.fastq.gz" "$R/JMF-2412-08-0031A.interleave.fastq.gz" \
  --reference "$O/votus.fna" \
  --methods count rpkm covered_fraction --min-read-percent-identity 95 \
  -p minimap2-sr -t 12 \
  -o "$O/coverm_contig_matrix_id95_T1-0003A.tsv" 2> "$O/coverm_id95.log"
echo "DONE $(date)"
