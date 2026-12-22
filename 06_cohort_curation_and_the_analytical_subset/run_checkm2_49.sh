#!/bin/bash
set -euo pipefail
GENOMES=${GENOMES:?set GENOMES to the folder of the 49 MAG FASTA files}
CHECKM2_DB=${CHECKM2_DB:?set CHECKM2_DB to the CheckM2 database, uniref100.KO.1.dmnd}
OUT=${OUT:-checkm2_49}
THREADS=${THREADS:-24}
n=$(ls "$GENOMES"/*.fa | wc -l); echo "genomes: $n"; [ "$n" -eq 49 ]
checkm2 --version
checkm2 predict --input "$GENOMES" -x fa --output-directory "$OUT" --threads "$THREADS" --database_path "$CHECKM2_DB"
