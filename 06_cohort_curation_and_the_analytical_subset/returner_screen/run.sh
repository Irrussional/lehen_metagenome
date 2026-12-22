#!/bin/bash
set -e -o pipefail
cd "$(dirname "$0")"
source ~/miniconda/etc/profile.d/conda.sh; conda activate methanol_env
python prep.py
grep '^>' all49.faa | grep -E '^>(0039A__spades_concoct__23|0039A__spades_metabat2__bin.33|0012A__megahit_concoct__20)~' | sed 's/^>//' > ret_ids.txt
python - <<'PY'
ids=set(open('ret_ids.txt').read().split()); keep=False
with open('ret.faa','w') as o:
    for l in open('all49.faa'):
        if l[0]=='>': keep=l[1:].strip() in ids
        if keep: o.write(l)
PY
mkdir -p tmp
diamond makedb --in all49.faa -d all49 --quiet
diamond blastp -q ret.faa -d all49 --tmpdir tmp --sensitive -k 250 -e 1e-5 -p 12 --quiet \
  --outfmt 6 qseqid sseqid pident length qlen slen evalue bitscore | \
awk 'BEGIN{FS=OFS="\t"; while((getline l < "bin_domain.tsv")>0){split(l,a,"\t"); D[a[1]]=a[2]}}
     {split($1,q,"~"); split($2,s,"~"); if(q[1]==s[1]) next; d=D[s[1]];
      k=$1 SUBSEP d SUBSEP "all"; if(!(k in B) || $8>B[k]){B[k]=$8; R[k]=$0}
      if($3<90){k=$1 SUBSEP d SUBSEP "lt90"; if(!(k in B) || $8>B[k]){B[k]=$8; R[k]=$0}}}
     END{for(k in R){split(k,z,SUBSEP); print z[3], z[2], R[k]}}' > dmnd_best2.tsv
minimap2 -x asm10 -c -N 10 -t 12 arch.fa returners.fa > ret_vs_arch.paf 2> mm.log
wc -l ret.faa dmnd_best2.tsv ret_vs_arch.paf; echo RUN_DONE
