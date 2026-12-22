#!/bin/bash
# CoverM genome against the 49 curated MAGs (../06_cohort_curation_and_the_analytical_subset/curation/genomes_49):
# minimap2-sr, >= 95 % read identity, trimmed mean 10-90. Libraries 0003A (T1), 0012A (T2), 0026A (T3), 0031A (T4),
# and 0009A, the duplicate T1 library, for the coverage check of Supplementary Methods section 3.
set -euo pipefail
GENOMES=${GENOMES:?set GENOMES to the folder of the 49 MAG FASTA files}
READS=${READS:?set READS to the folder of the read libraries}
OUT=${OUT:-coverm_49}
THREADS=${THREADS:-12}
mkdir -p "$OUT"
n=$(ls "$GENOMES"/*.fa | wc -l); echo "genomes: $n"; [ "$n" -eq 49 ]
echo "coverm $(coverm --version | awk '{print $2}'), minimap2 $(minimap2 --version)" > "$OUT/versions.txt"
for S in 0003A 0012A 0026A 0031A 0009A; do
  MAIN="$OUT/${S}_coverm_49_tm10-90.tsv"
  [ -s "$MAIN" ] && { echo "$S already done"; continue; }
  coverm genome \
    --interleaved "$READS/JMF-2412-08-${S}.interleave.fastq.gz" \
    --genome-fasta-directory "$GENOMES" \
    --genome-fasta-extension fa \
    --mapper minimap2-sr \
    --methods mean relative_abundance covered_fraction trimmed_mean \
    --trim-min 10 --trim-max 90 \
    --min-read-percent-identity 95 \
    --threads "$THREADS" \
    --output-file "$MAIN.part" \
    2>> "$OUT/coverm_${S}.log"
  mv "$MAIN.part" "$MAIN"
done
