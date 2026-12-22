#!/bin/bash
set -u
source ~/miniconda/etc/profile.d/conda.sh
C=${LEHEN_ROOT:-.}/3_AZA_Final/07_gene_centric_diffabund/catalogue_4asm
K=${LEHEN_STORE:-.}/DATABASES/kofamkoala_db
ASM=${LEHEN_ROOT:-.}/2_JMF_analyses/DRAM/dram_assembly/ASSEMBLY
W=$HOME/catalogue_4asm_work
mkdir -p "$W/tmp" "$C/logs" "$C/binned"
export TMPDIR="$W/tmp"
log(){ echo "$(date '+%F %T') $*"; }

track_kofam() {
  conda activate kofam_env
  L=$C/logs/kofam.log; log "START $(exec_annotation --version 2>&1 | head -1)" > "$L"
  mkdir -p "$W/kofam_db"
  if [ ! -f "$W/kofam_db/.staged" ]; then
    rm -rf "$W/kofam_db/profiles"; cp -r "$K/profiles" "$W/kofam_db/" && cp "$K/ko_list" "$W/kofam_db/" && touch "$W/kofam_db/.staged"
  fi
  cp "$C/proteins.faa" "$W/proteins.faa"
  log "inputs staged: $(ls "$W/kofam_db/profiles" | wc -l) profile entries, $(grep -c '^>' "$W/proteins.faa") proteins" >> "$L"
  rm -rf "$W/kofam_tmp"
  exec_annotation -o "$W/kofam_detail.tsv" -f detail-tsv -p "$W/kofam_db/profiles" -k "$W/kofam_db/ko_list" \
    --cpu 14 --tmp-dir "$W/kofam_tmp" "$W/proteins.faa" >> "$L" 2>&1
  rc=$?
  if [ $rc -eq 0 ] && [ -s "$W/kofam_detail.tsv" ]; then
    cp "$W/kofam_detail.tsv" "$C/kofam_detail.tsv"
    awk -F'\t' '$1=="*"{print $2"\t"$3"\t"$5"\t"$4}' "$C/kofam_detail.tsv" > "$C/kofam_assigned.tsv"
    log "EXIT 0; assigned rows $(wc -l < "$C/kofam_assigned.tsv"); genes with KO $(cut -f1 "$C/kofam_assigned.tsv" | sort -u | wc -l)" >> "$L"
    touch "$C/logs/KOFAM_DONE"
  else
    log "FAILED rc=$rc" >> "$L"
  fi
}

track_cluster() {
  conda activate dram_env
  L=$C/logs/cluster.log; log "START $(mmseqs version)" > "$L"
  rm -rf "$W/mmseqs_tmp"
  if mmseqs easy-linclust "$C/genes.fna" "$W/genes95" "$W/mmseqs_tmp" \
       --min-seq-id 0.95 -c 0.8 --cov-mode 1 --threads 8 >> "$L" 2>&1; then
    cp "$W/genes95_rep_seq.fasta" "$C/genes95_rep.fna"
    cp "$W/genes95_cluster.tsv" "$C/genes95_cluster.tsv"
    log "EXIT 0; representatives $(grep -c '^>' "$C/genes95_rep.fna")" >> "$L"
    touch "$C/logs/CLUSTER_DONE"
  else
    log "FAILED" >> "$L"; return 1
  fi
}

TRACKS=${TRACKS:-kofam cluster}
log "launch: $TRACKS"
for t in $TRACKS; do
  case $t in
    kofam) ( track_kofam ) & ;;
    cluster) ( track_cluster ) & ;;
  esac
done
wait
log "all tracks finished"
ls "$C/logs"
