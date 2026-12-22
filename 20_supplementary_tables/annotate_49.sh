#!/usr/bin/env bash
# Prodigal (single mode, table 11) and a targeted KofamScan on the 49 MAGs, the gene calls behind Table S8.
#   GENOMES   folder of the 49 final MAG FASTA files
#   KOFAM_DB  KofamScan database folder (profiles/ and ko_list)
#   ANNOT     output folder (prodigal/ and kofam/)
set -euo pipefail
GENOMES=${GENOMES:?set GENOMES}; KOFAM_DB=${KOFAM_DB:?set KOFAM_DB}; ANNOT=${ANNOT:?set ANNOT}
mkdir -p "$ANNOT/prodigal" "$ANNOT/kofam"
cd "$ANNOT"
KOS="K10670 K10671 K10672 K21576 K21577 K21578 K21579 K21583 K21584 K01008 K01042 K03833 K00384 \
K00625 K13788 K00925 K01905 K22224 K24012 K04072 K03738 K00001 K13953 K13954 K18857 K04022 K08325 K00132 K04073 \
K00626 K00074 K01715 K00248 K03521 K03522 K01034 K01035 K00929 K00634 K19709 K18118"
for f in "$GENOMES"/*.fa; do m=$(basename "$f" .fa)
  [ -s prodigal/$m.faa ] || prodigal -q -p single -g 11 -i "$f" -a prodigal/$m.faa -o prodigal/$m.gff -f gff
done
for f in prodigal/*.faa; do m=$(basename "$f" .faa); sed "s/^>/>${m}~/" "$f"; done | sed 's/\*$//' > all49.faa
# exec_annotation takes the KO from each profile file name: one profile per file
rm -rf kofam/profiles_target kofam/tmp; mkdir -p kofam/profiles_target
for k in $KOS; do cp "$KOFAM_DB/profiles/$k.hmm" kofam/profiles_target/; done
exec_annotation -p kofam/profiles_target -k "$KOFAM_DB/ko_list" --cpu "${THREADS:-6}" --tmp-dir kofam/tmp \
  -f detail-tsv -o kofam/all49_target.tsv all49.faa
