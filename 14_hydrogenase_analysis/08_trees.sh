#!/usr/bin/env bash
# Trees of the group 3d and 4d large subunits: MAFFT 7.525 (L-INS-i), columns with more than 50 % gaps removed,
# IQ-TREE 2.3.6 with ModelFinder, 1000 ultrafast bootstraps and 1000 SH-aLRT replicates.
set -euo pipefail
cd "$(dirname "$0")/trees"
MAFFT=${MAFFT:-mafft}; IQ=${IQTREE:-iqtree2}
for g in nife4d nife3d; do
  $MAFFT --localpair --maxiterate 1000 --thread 8 --quiet $g.faa > $g.aln
  python3 - "$g" <<'PY'
import sys
g=sys.argv[1]; s={}; cur=None
for l in open(g+".aln"):
    l=l.strip()
    if l.startswith(">"): cur=l[1:]; s[cur]=[]
    elif l: s[cur].append(l)
s={k:"".join(v) for k,v in s.items()}; L=len(next(iter(s.values()))); n=len(s)
keep=[i for i in range(L) if sum(v[i]=="-" for v in s.values())/n<=0.5]
with open(g+".trim.aln","w") as o:
    for k,v in s.items(): o.write(">"+k+"\n"+"".join(v[i] for i in keep)+"\n")
print(g,"columns",L,"->",len(keep))
PY
  $IQ -s $g.trim.aln -m MFP -B 1000 -alrt 1000 -T 8 --prefix $g -redo --quiet
  grep -E "Best-fit model|Log-likelihood of the tree" $g.iqtree | head -2
done
