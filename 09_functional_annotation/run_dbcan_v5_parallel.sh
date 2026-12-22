#!/usr/bin/env bash

export LEHEN_ROOT="${LEHEN_ROOT:-.}"
set -uo pipefail

PROT_TMP=/tmp/per_mag_proteins
DB_TMP=/tmp/dbcan_db
OUT_BASE=${LEHEN_ROOT:-.}/3_AZA_Final/03_annotation/v5/dbcan_per_mag
LOG=${LEHEN_ROOT:-.}/3_AZA_Final/03_annotation/v5/dbcan_run.log
PARALLEL=${PARALLEL:-4}

mkdir -p "$OUT_BASE"

run_one() {
  local mag=$1
  local faa="$PROT_TMP/${mag}.faa"
  local out="$OUT_BASE/$mag"
  if [[ -s "$out/overview.tsv" ]]; then
    echo "[$(date '+%H:%M:%S')] skip $mag (already done)" >> "$LOG"
    return 0
  fi
  mkdir -p "$out"
  echo "[$(date '+%H:%M:%S')] start $mag" >> "$LOG"
  run_dbcan CAZyme_annotation \
    --input_raw_data "$faa" \
    --output_dir "$out" \
    --db_dir "$DB_TMP" \
    --mode protein \
    >> "$LOG" 2>&1 || echo "[$(date '+%H:%M:%S')] FAIL $mag" >> "$LOG"
  echo "[$(date '+%H:%M:%S')] done $mag" >> "$LOG"
}
export -f run_one
export PROT_TMP DB_TMP OUT_BASE LOG

echo "[$(date '+%H:%M:%S')] starting parallel dbCAN5 (parallel=$PARALLEL) on /tmp paths" >> "$LOG"

ls "$PROT_TMP"/*.faa | xargs -n1 -I{} basename {} .faa | xargs -P "$PARALLEL" -I{} bash -c 'run_one "$@"' _ {}

echo "[$(date '+%H:%M:%S')] all MAGs done. Aggregating..." >> "$LOG"

python3 - <<'PY' >> "$LOG" 2>&1
import os, glob, csv, collections
OUT_BASE = os.environ.get("LEHEN_ROOT", ".") + "/3_AZA_Final/03_annotation/v5/dbcan_per_mag"
DST = os.environ.get("LEHEN_ROOT", ".") + "/3_AZA_Final/03_annotation/v5/cazyme_family_counts.tsv"
PROT_DIR = "/tmp/per_mag_proteins"
counts = collections.defaultdict(lambda: collections.Counter())
for d in sorted(glob.glob(f"{OUT_BASE}/*")):
    if not os.path.isdir(d): continue
    mag = os.path.basename(d)
    overview = os.path.join(d, "overview.tsv")
    if not os.path.exists(overview): continue
    with open(overview) as f:
        rdr = csv.DictReader(f, delimiter='\t')
        for r in rdr:
            try:
                ntools = int(r.get('#ofTools', r.get('Tools', 0)))
            except (ValueError, TypeError):
                ntools = 0
            if ntools < 2: continue
            fam = (r.get('Recommend Results') or r.get('family') or '').strip()
            if not fam or fam in ('-', '#N/A'): continue
            primary = fam.split(',')[0].split('+')[0].split('(')[0].strip()
            if primary:
                counts[mag][primary] += 1

cohort = sorted(os.path.basename(p)[:-4] for p in glob.glob(f"{PROT_DIR}/*.faa"))
families = sorted({f for d in counts.values() for f in d})
with open(DST, 'w') as o:
    o.write("mag_id\t" + "\t".join(families) + "\n")
    for m in cohort:
        row = [m] + [str(counts[m].get(f, 0)) for f in families]
        o.write("\t".join(row) + "\n")
print(f"[python] wrote {DST} with {len(cohort)} rows × {len(families)} families")
PY

echo "[$(date '+%H:%M:%S')] dbCAN run DONE." >> "$LOG"
