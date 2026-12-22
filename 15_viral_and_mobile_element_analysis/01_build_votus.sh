#!/bin/bash
set -e
BL=${BLAST_BIN:-$(dirname "$(command -v blastn)")}
G="${LEHEN_ROOT:-.}/3_AZA_Final/20_virome/2395_ geNomad-dual-assembly-results"
O=${LEHEN_ROOT:-.}/3_AZA_Final/20_virome/coverm
mkdir -p "$O"
: > "$O/pooled.fna"
pool () { awk -v p="$1" '/^>/{sub(/^>/,">"p"__")}1' "$G/geNomad on dataset $2_ virus fasta.fasta" >> "$O/pooled.fna"; }
pool T1c 1934
pool T2  1931
pool T3  1932
pool T4  1933
echo "pooled contigs: $(grep -c '^>' "$O/pooled.fna")"
"$BL/makeblastdb" -in "$O/pooled.fna" -dbtype nucl -out "$O/pooleddb" >/dev/null 2>&1
"$BL/blastn" -query "$O/pooled.fna" -db "$O/pooleddb" \
  -outfmt '6 qseqid sseqid pident length qlen slen qstart qend sstart send' \
  -max_target_seqs 10000 -perc_identity 90 -num_threads 8 -out "$O/blast.tsv"
echo "blast rows: $(wc -l < "$O/blast.tsv")"
