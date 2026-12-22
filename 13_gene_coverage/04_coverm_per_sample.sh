#!/bin/bash
set -u
source ~/miniconda/etc/profile.d/conda.sh
conda activate methanol_env
C=${LEHEN_ROOT:-.}/3_AZA_Final/07_gene_centric_diffabund/catalogue_4asm
R=${LEHEN_STORE:-.}/sequencing/JMF-2412-08_metagenome_LESP/clean_reads
W=$HOME/catalogue_4asm_work
REF=$W/genes95_rep_seq.fasta
THREADS=${THREADS:-12}
SORT_MEM=${SORT_MEM:-300M}
MIN_ID=${MIN_ID:-95}
TAG=${TAG:-id$MIN_ID}
export TMPDIR="$W/tmp"
mkdir -p "$TMPDIR" "$C/logs" "$W/bin"
L=$C/logs/coverm_$TAG.log
log(){ echo "$(date '+%F %T') $*"; }

REAL_SAMTOOLS=$(command -v samtools)
cat > "$W/bin/samtools" <<EOF
#!/bin/bash
if [ "\$1" = sort ]; then shift; exec "$REAL_SAMTOOLS" sort -m $SORT_MEM "\$@"; fi
exec "$REAL_SAMTOOLS" "\$@"
EOF
chmod +x "$W/bin/samtools"
export PATH="$W/bin:$PATH"

cmp -s "$REF" "$C/genes95_rep.fna" || { log "reference differs from genes95_rep.fna; stop" >> "$L"; exit 1; }
log "START $(coverm --version 2>&1); reference $(grep -c '^>' "$REF") representatives; min read identity $MIN_ID %; threads $THREADS, sort memory $SORT_MEM per thread" >> "$L"

for S in 0003A 0012A 0026A 0031A; do
  O=$W/cov_${S}_$TAG.tsv
  if [ -f "$W/cov_${S}_$TAG.done" ] && [ -s "$O" ]; then log "$S already done" >> "$L"; continue; fi
  rm -f "$O.tmp"
  log "$S mapping" >> "$L"
  if nice -n 10 coverm contig --interleaved "$R/JMF-2412-08-$S.interleave.fastq.gz" --reference "$REF" \
       --min-read-percent-identity "$MIN_ID" \
       --methods count mean covered_fraction -p minimap2-sr -t "$THREADS" -o "$O.tmp" >> "$L" 2>&1 \
     && [ -s "$O.tmp" ]; then
    mv "$O.tmp" "$O"; touch "$W/cov_${S}_$TAG.done"; cp "$O" "$C/gene_coverage_${S}_$TAG.tsv"
    log "$S EXIT 0; rows $(($(wc -l < "$O") - 1))" >> "$L"
  else
    log "$S FAILED" >> "$L"; exit 1
  fi
done

python3 - "$W" "$TAG" <<'PY' >> "$L" 2>&1 || { log "join FAILED" >> "$L"; exit 1; }
import sys
W, TAG = sys.argv[1], sys.argv[2]
cols, ids, data = [], None, []
for s in ("0003A", "0012A", "0026A", "0031A"):
    with open(f"{W}/cov_{s}_{TAG}.tsv") as f:
        head = f.readline().rstrip("\n").split("\t")
        body = [l.rstrip("\n").split("\t") for l in f]
    order = [r[0] for r in body]
    if ids is None:
        ids = order
    assert order == ids, f"{s}: representative order differs"
    cols += head[1:]
    data.append(body)
with open(f"{W}/gene_coverage_4asm_{TAG}_T1-0003A.tsv", "w") as o:
    o.write("\t".join(["Contig"] + cols) + "\n")
    for i, g in enumerate(ids):
        o.write("\t".join([g] + [x for d in data for x in d[i][1:]]) + "\n")
print(f"joined {len(ids)} representatives x {len(cols)} columns")
PY
cp "$W/gene_coverage_4asm_${TAG}_T1-0003A.tsv" "$C/gene_coverage_4asm_${TAG}_T1-0003A.tsv"
touch "$C/logs/COVERM_${TAG}_DONE"
log "COVERM_${TAG}_DONE" >> "$L"
