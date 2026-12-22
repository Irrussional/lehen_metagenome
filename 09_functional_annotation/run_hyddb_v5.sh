#!/usr/bin/env bash

set -euo pipefail

V5=${LEHEN_ROOT:-.}/3_AZA_Final/03_annotation/v5
PROT=$V5/per_mag_proteins
HYDDB=$V5/hyddb_db
HMM=$HYDDB/repo/hmm_profiles/HydDB_all_MM2022.hmm
DMND=$HYDDB/HydDB_all.dmnd
WORK=$V5/hyddb_work
OUT=$V5/hyddb_calls.tsv
LOG=$V5/hyddb_run.log
mkdir -p "$WORK"
: > "$LOG"

echo "[$(date)] starting HydDB run" >> "$LOG"
echo -e "mag_id\torf_id\thyddb_class\thyddb_subclass\tbitscore\te_value\tpct_identity" > "$OUT"

for faa in "$PROT"/*.faa; do
  mag=$(basename "$faa" .faa)
  domtbl=$WORK/${mag}.hmm.domtbl
  cands=$WORK/${mag}.candidates.faa
  dmnd_out=$WORK/${mag}.diamond.tsv

  hmmsearch --cpu 4 --domtblout "$domtbl" --domT 15.9 \
    "$HMM" "$faa" > /dev/null 2>>"$LOG"

  awk -v mag="$mag" 'BEGIN{OFS="\t"}
       $1 ~ /^#/ {next}
       {
         hmm=$4; orf=$1; bit=$8;
         pass=0;
         if (hmm ~ /NiFe/ && bit >= 34.5) pass=1;
         else if (hmm ~ /FeFe/ && bit >= 15.9) pass=1;
         else if (hmm ~ /Fe.only/ && bit >= 54.4) pass=1;
         if (pass) print orf, hmm, bit;
       }' "$domtbl" > "$WORK/${mag}.passed.tsv"

  if [[ ! -s "$WORK/${mag}.passed.tsv" ]]; then
    continue
  fi

  cut -f1 "$WORK/${mag}.passed.tsv" | sort -u > "$WORK/${mag}.cand_ids.txt"
  awk 'BEGIN{w=0} /^>/ {h=substr($1,2); w=(h in T)} {if(w) print}' \
       T="$WORK/${mag}.cand_ids.txt" "$faa" > "$cands" || true
  if command -v seqkit >/dev/null 2>&1; then
    seqkit grep -n -f "$WORK/${mag}.cand_ids.txt" "$faa" > "$cands" 2>>"$LOG"
  else
    python3 - "$faa" "$WORK/${mag}.cand_ids.txt" "$cands" <<'PY' 2>>"$LOG"
import sys
faa, ids_path, out = sys.argv[1:4]
ids = {l.strip() for l in open(ids_path) if l.strip()}
keep=False
with open(out,'w') as o, open(faa) as f:
    for line in f:
        if line.startswith('>'):
            keep = line[1:].split()[0] in ids
        if keep:
            o.write(line)
PY
  fi

  diamond blastp --quiet --threads 4 --max-target-seqs 1 --evalue 1e-10 \
    --outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore \
    -q "$cands" -d "$DMND" -o "$dmnd_out" 2>>"$LOG" || true

  python3 - "$WORK/${mag}.passed.tsv" "$dmnd_out" "$mag" >> "$OUT" <<'PY' 2>>"$LOG"
import sys
passed_tsv, dmnd_tsv, mag = sys.argv[1:4]
hmm = {}
for l in open(passed_tsv):
    orf, h, b = l.rstrip('\n').split('\t')
    hmm[orf] = (h, b)
sub = {}
try:
    for l in open(dmnd_tsv):
        f = l.rstrip('\n').split('\t')
        if f[0] in sub: continue
        sub[f[0]] = (f[1], f[10], f[2])
except FileNotFoundError:
    pass
for orf, (h, b) in hmm.items():
    s = sub.get(orf, ('-', '-', '-'))
    print(f"{mag}\t{orf}\t{h}\t{s[0]}\t{b}\t{s[1]}\t{s[2]}")
PY
done

echo "[$(date)] HydDB run DONE. Hits in output: $(($(wc -l < $OUT) - 1))" >> "$LOG"
