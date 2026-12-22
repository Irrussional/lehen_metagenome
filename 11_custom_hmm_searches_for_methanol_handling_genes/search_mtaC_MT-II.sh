#!/usr/bin/env bash
# Search the mtaC and bacterial MT-II profiles against the proteins of the 76 representatives (names MAG~contig_orf).
# The tables are read by 10_metabolic_guild_assignment/metabolic_guild_assignment.py. Run from the root of the repository.
set -euo pipefail

PROTEINS=${PROTEINS:-${LEHEN_ROOT:-.}/3_AZA_Final/03_annotation/v5/v5_proteins.faa}
DIR=11_custom_hmm_searches_for_methanol_handling_genes

for h in mtaC MT-II_bacterial; do
  hmmsearch --cpu "${THREADS:-4}" -E 1e-5 --noali --tblout "$DIR/${h}_hits.tbl" "$DIR/hmm/$h.hmm" "$PROTEINS" > /dev/null
done
