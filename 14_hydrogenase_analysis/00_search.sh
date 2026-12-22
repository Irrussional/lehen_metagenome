#!/usr/bin/env bash
# Hydrogenases of the 49 MAGs. The proteins are searched with the HydDB profile HMMs (hmmsearch, HMMER 3.4), and each
# hit is compared by BLASTP (BLAST+ 2.17.0) with all HydDB references and, separately, with those of groups 3d and 4d.
# Run from this folder. Output in work/.
#   PROTEINS  folder of Prodigal proteins, one <mag_id>.faa per MAG
#   HYDDB     HydDB repository (hmm_profiles/HydDB_all_MM2022.hmm, fastas/HydDB_all_hydrogenases.faa)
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

# BLAST does not accept some characters in the HydDB headers. The references are numbered r1 to rN.
awk '/^>/{n++; h=substr($0,2); print "r" n "\t" h > "work/hyddb_idmap.tsv"; print ">r" n; next} {print}' \
  "$HYDDB/fastas/HydDB_all_hydrogenases.faa" > work/hyddb_ref.faa
awk -F'\t' '$2 ~ /Group_3d|Group_4d/{print $1}' work/hyddb_idmap.tsv > work/ref_3d4d.ids
awk 'NR==FNR{k[">"$1]=1; next} /^>/{p=($1 in k)} p' work/ref_3d4d.ids work/hyddb_ref.faa > work/hyddb_ref_3d4d.faa

# proteins at or above the bit score of their class (NiFe 34.5, FeFe 15.9, Fe 54.4)
awk '!/^#/{c=$3; s=$6; t=(c=="NiFe")?34.5:(c=="FeFe")?15.9:54.4; if (s>=t) print $1}' work/hyddb_hmm.tbl | sort -u > work/hmm_hits.ids
awk 'NR==FNR{k[$1]=1; next} /^>/{split(substr($0,2),a," "); p=(a[1] in k); if (p) {print ">" a[1]; next}} p' \
  work/hmm_hits.ids work/proteins_49.faa | sed "/^>/!s/\*$//" > work/hmm_hits.faa

"$MAKEBLASTDB" -in work/hyddb_ref.faa -dbtype prot -out work/hyddb_blast > /dev/null
"$MAKEBLASTDB" -in work/hyddb_ref_3d4d.faa -dbtype prot -out work/hyddb_3d4d > /dev/null
"$BLASTP" -query work/hmm_hits.faa -db work/hyddb_blast -evalue 1e-5 -max_target_seqs 5 -outfmt "$FMT" -num_threads "$THREADS" > work/hmm_hits_vs_hyddb.tsv
"$BLASTP" -query work/hmm_hits.faa -db work/hyddb_3d4d -outfmt "$FMT" -num_threads "$THREADS" > work/hmm_hits_vs_3d4d.tsv
