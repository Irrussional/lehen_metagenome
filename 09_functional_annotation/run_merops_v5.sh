#!/usr/bin/env bash

set -euo pipefail

V5=${LEHEN_ROOT:-.}/3_AZA_Final/03_annotation/v5
PROT=$V5/per_mag_proteins
DMND=$V5/merops_db/meropsscan.dmnd
LIB=$V5/merops_db/meropsscan.lib
WORK=$V5/merops_work
OUT_LONG=$V5/merops_hits.tsv
OUT_COUNTS=$V5/merops_family_counts.tsv
LOG=$V5/merops_run.log
mkdir -p "$WORK"
: > "$LOG"

echo "[$(date)] starting MEROPS run" >> "$LOG"
echo -e "mag_id\torf_id\tmerops_id\tmember_code\tfamily_code\tpident\tbitscore\tevalue" > "$OUT_LONG"

HEADERS=$WORK/header_to_codes.tsv
grep "^>" "$LIB" | awk 'BEGIN{OFS="\t"}{
  id = substr($1, 2);
  match($0, /\[[A-Z][0-9]+\.[0-9]+\]/);
  member = substr($0, RSTART+1, RLENGTH-2);
  family = substr(member, 1, index(member, ".") - 1);
  print id, member, family;
}' > "$HEADERS"

for faa in "$PROT"/*.faa; do
  mag=$(basename "$faa" .faa)
  out=$WORK/${mag}.diamond.tsv
  diamond blastp --quiet --threads 4 --max-target-seqs 1 --evalue 1e-10 \
    --query-cover 50 --id 30 \
    --outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore \
    -q "$faa" -d "$DMND" -o "$out" 2>>"$LOG"

  python3 - "$out" "$HEADERS" "$mag" >> "$OUT_LONG" <<'PY' 2>>"$LOG"
import sys
dmnd_tsv, headers_tsv, mag = sys.argv[1:4]
codes = {}
for l in open(headers_tsv):
    mid, member, family = l.rstrip('\n').split('\t')
    codes[mid] = (member, family)
for l in open(dmnd_tsv):
    f = l.rstrip('\n').split('\t')
    qid, sid, pident, evalue, bit = f[0], f[1], f[2], f[10], f[11]
    member, family = codes.get(sid, ('-', '-'))
    print(f"{mag}\t{qid}\t{sid}\t{member}\t{family}\t{pident}\t{bit}\t{evalue}")
PY
done

python3 - "$OUT_LONG" "$OUT_COUNTS" <<'PY' 2>>"$LOG"
import sys, collections, csv
src, dst = sys.argv[1:3]
counts = collections.defaultdict(lambda: collections.Counter())
with open(src) as f:
    rdr = csv.DictReader(f, delimiter='\t')
    for r in rdr:
        if r['family_code'] and r['family_code'] != '-':
            counts[r['mag_id']][r['family_code']] += 1
mags = sorted(counts)
families = sorted({fam for d in counts.values() for fam in d})
with open(dst, 'w') as o:
    o.write("mag_id\t" + "\t".join(families) + "\n")
    for m in mags:
        row = [m] + [str(counts[m].get(f, 0)) for f in families]
        o.write("\t".join(row) + "\n")
PY

echo "[$(date)] MEROPS run DONE. Long hits: $(($(wc -l < $OUT_LONG) - 1)); MAGs in counts matrix: $(($(wc -l < $OUT_COUNTS) - 1))" >> "$LOG"
