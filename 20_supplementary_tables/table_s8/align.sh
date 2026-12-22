#!/usr/bin/env bash
# Table S9, step 2. Aligns NODE_1726 to bin.013, to NODE_186 of T3 and to the rest of the M. mazei MAG, calls genes on
# them (Prodigal, -p meta), annotates these with KofamScan and compares them by blastp. Tools on the PATH.
#   S8_WORK   work folder of extract.py
#   KOFAM_DB  KofamScan database folder
set -euo pipefail
W=${S8_WORK:?set S8_WORK}; DB=${KOFAM_DB:?set KOFAM_DB}
cd "$W"
for t in bin013 0026A_NODE_186 mazei_rest; do
  minimap2 -c -x asm20 --secondary=no $t.fa NODE_1726.fa > NODE_1726_vs_$t.paf 2>/dev/null
done
# contigs of bin.013 to which NODE_1726 aligns
cut -f6 NODE_1726_vs_bin013.paf | sort -u > bin013_hit_contigs.txt
seqkit grep -f bin013_hit_contigs.txt bin013.fa > bin013_hits.fa 2>/dev/null || \
  python3 - <<'EOF'
ids=set(open('bin013_hit_contigs.txt').read().split())
out=open('bin013_hits.fa','w');keep=False
for l in open('bin013.fa'):
    if l.startswith('>'): keep=l[1:].split()[0] in ids
    if keep: out.write(l)
EOF
cat NODE_1726.fa bin013_hits.fa 0026A_NODE_186.fa > locus_seqs.fa
prodigal -q -p meta -i locus_seqs.fa -a locus_genes.faa -o locus_genes.gff -f gff
sed -i 's/\*$//' locus_genes.faa
exec_annotation -p $DB/profiles -k $DB/ko_list --cpu 6 --tmp-dir kofam_tmp -f detail-tsv -o locus_kofam.tsv locus_genes.faa
blastp -query locus_genes.faa -subject locus_genes.faa -outfmt "6 qseqid sseqid pident length qlen slen evalue bitscore" -evalue 1e-10 > locus_allvsall.blastp
echo done
