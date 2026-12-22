#!/usr/bin/env bash
# Hydrogenase search of the 49 MAGs. HydDB profile HMMs (HydDB_all_MM2022.hmm; HMMER 3.4 hmmsearch, E <= 1e-5),
# then BLASTP (BLAST+ 2.17.0) of every HMM hit against all HydDB reference sequences (E <= 1e-5) and against the
# group 3d and 4d references alone. Run from this folder.
#   PROTEINS  folder of Prodigal proteins, one <mag_id>.faa per MAG
#   HYDDB     HydDB repository (hmm_profiles/HydDB_all_MM2022.hmm, fastas/HydDB_all_hydrogenases.faa)
# Outputs in work/: proteins_49.faa, hyddb_hmm.tbl, hyddb_idmap.tsv, hmm_hits.faa, hmm_hits_vs_hyddb.tsv, hmm_hits_vs_3d4d.tsv
set -euo pipefail
: "${PROTEINS:?}"; : "${HYDDB:?}"
BLASTP=${BLASTP:-blastp}; MAKEBLASTDB=${MAKEBLASTDB:-makeblastdb}; THREADS=${THREADS:-8}
mkdir -p work
FMT="6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore"

: > work/proteins_49.faa
cut -f1 data/mags_49.tsv | while read -r m; do
  sed "s/^>/>${m}|/" "$PROTEINS/$m.faa" >> work/proteins_49.faa
done

hmmsearch --cpu "$THREADS" -E 1e-5 --tblout work/hyddb_hmm.tbl -o /dev/null \
  "$HYDDB/hmm_profiles/HydDB_all_MM2022.hmm" work/proteins_49.faa

# HydDB headers carry characters BLAST does not accept as identifiers: number the references r1..rN
awk '/^>/{n++; h=substr($0,2); print "r" n "\t" h > "work/hyddb_idmap.tsv"; print ">r" n; next} {print}' \
  "$HYDDB/fastas/HydDB_all_hydrogenases.faa" > work/hyddb_ref.faa
awk -F'\t' '$2 ~ /Group_3d|Group_4d/{print $1}' work/hyddb_idmap.tsv > work/ref_3d4d.ids
awk 'NR==FNR{k[">"$1]=1; next} /^>/{p=($1 in k)} p' work/ref_3d4d.ids work/hyddb_ref.faa > work/hyddb_ref_3d4d.faa

# proteins with an HMM hit at or above the class threshold (NiFe 34.5, FeFe 15.9, Fe 54.4 bits)
awk '!/^#/{c=$3; s=$6; t=(c=="NiFe")?34.5:(c=="FeFe")?15.9:54.4; if (s>=t) print $1}' work/hyddb_hmm.tbl | sort -u > work/hmm_hits.ids
awk 'NR==FNR{k[$1]=1; next} /^>/{split(substr($0,2),a," "); p=(a[1] in k); if (p) {print ">" a[1]; next}} p' \
  work/hmm_hits.ids work/proteins_49.faa | sed "/^>/!s/\*$//" > work/hmm_hits.faa

"$MAKEBLASTDB" -in work/hyddb_ref.faa -dbtype prot -out work/hyddb_blast > /dev/null
"$MAKEBLASTDB" -in work/hyddb_ref_3d4d.faa -dbtype prot -out work/hyddb_3d4d > /dev/null
"$BLASTP" -query work/hmm_hits.faa -db work/hyddb_blast -evalue 1e-5 -max_target_seqs 5 -outfmt "$FMT" -num_threads "$THREADS" > work/hmm_hits_vs_hyddb.tsv
"$BLASTP" -query work/hmm_hits.faa -db work/hyddb_3d4d -outfmt "$FMT" -num_threads "$THREADS" > work/hmm_hits_vs_3d4d.tsv
