#!/bin/bash
set -u
source ~/miniconda/etc/profile.d/conda.sh
C=${LEHEN_ROOT:-.}/3_AZA_Final/07_gene_centric_diffabund/catalogue_4asm
ASM=${LEHEN_ROOT:-.}/2_JMF_analyses/DRAM/dram_assembly/ASSEMBLY
W=$HOME/catalogue_4asm_work
OLD=$C/_mixed_floor_2500bp
mkdir -p "$W/recall" "$W/tmp" "$OLD/logs"
export TMPDIR="$W/tmp"
log(){ echo "$(date '+%F %T') $*"; }

if [ ! -f "$OLD/.moved" ]; then
  for f in proteins.faa genes.fna genes.tsv genes95_rep.fna genes95_cluster.tsv genes_binned.tsv \
           kofam_detail.tsv kofam_assigned.tsv; do
    [ -e "$C/$f" ] && mv "$C/$f" "$OLD/"
  done
  mv "$C"/logs/* "$OLD/logs/" 2>/dev/null
  touch "$OLD/.moved"
fi
mkdir -p "$C/logs"
L=$C/logs/harmonise.log

conda activate dram_env
log "prodigal: $(prodigal -v 2>&1 | tail -1)" > "$L"
for S in 0012A 0026A 0031A; do
  ( cp "$ASM/JMF-2412-08-${S}_spades_scaffolds_1000bp.fasta" "$W/recall/$S.fasta"
    prodigal -p meta -q -i "$W/recall/$S.fasta" -a "$W/recall/$S.faa" -d "$W/recall/$S.fna" \
      -f gff -o "$W/recall/$S.gff" ) &
done
wait
for S in 0012A 0026A 0031A; do log "$S: $(grep -c '^>' "$W/recall/$S.faa") genes" >> "$L"; done
conda deactivate

python3 "$C/01_rebuild_1kb.py" >> "$L" 2>&1
grep -q REBUILD_OK "$L" || { log "rebuild FAILED" >> "$L"; exit 1; }

track_kofam_topup() {
  conda activate kofam_env
  local K=$C/logs/kofam_topup.log
  log "START $(exec_annotation --version 2>&1 | head -1)" > "$K"
  cp "$C/proteins_new.faa" "$W/proteins_new.faa"
  log "proteins to annotate: $(grep -c '^>' "$W/proteins_new.faa")" >> "$K"
  rm -rf "$W/kofam_tmp"
  if exec_annotation -o "$W/kofam_new_detail.tsv" -f detail-tsv -p "$W/kofam_db/profiles" \
       -k "$W/kofam_db/ko_list" --cpu 14 --tmp-dir "$W/kofam_tmp" "$W/proteins_new.faa" >> "$K" 2>&1 \
     && [ -s "$W/kofam_new_detail.tsv" ]; then
    { grep '^#' "$W/kofam_new_detail.tsv"
      awk -F'\t' 'NR==FNR{k[$1]; next} /^#/{next} ($2 in k)' "$C/kofam_reused_ids.txt" "$OLD/kofam_detail.tsv"
      grep -v '^#' "$W/kofam_new_detail.tsv"; } > "$W/kofam_detail_merged.tsv"
    cp "$W/kofam_detail_merged.tsv" "$C/kofam_detail.tsv"
    awk -F'\t' '$1=="*"{print $2"\t"$3"\t"$5"\t"$4}' "$C/kofam_detail.tsv" > "$C/kofam_assigned.tsv"
    log "EXIT 0; genes with KO $(cut -f1 "$C/kofam_assigned.tsv" | sort -u | wc -l)" >> "$K"
    touch "$C/logs/KOFAM_DONE"
  else
    log "FAILED" >> "$K"
  fi
}

( track_kofam_topup ) &
TRACKS=cluster bash "$C/run_tracks.sh" > "$C/logs/run_tracks.out" 2>&1 &
wait
log "harmonise finished: $(ls "$C/logs" | tr '\n' ' ')" >> "$L"
