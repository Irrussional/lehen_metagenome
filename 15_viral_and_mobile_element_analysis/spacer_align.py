import os
S = os.environ.get("SPACER_INPUTS", os.environ.get("LEHEN_ROOT", ".") + "/3_AZA_Final/09_virome/crispr_wholeassembly_2026-09-18/inputs") + "/"
def fa(p):
    d={};n=None
    for l in open(p):
        l=l.strip()
        if l.startswith(">"): n=l[1:].split()[0]; d[n]=[]
        elif n: d[n].append(l.upper())
    return {k:"".join(v) for k,v in d.items()}
rc=lambda s:s[::-1].translate(str.maketrans("ACGT","TGCA"))
sp=fa(S+"sp.fa"); ph={**fa(S+"t2phage.fna"),**fa(S+"t3phage.fna")}
for sn,s in sp.items():
    best=None
    for cn,c in ph.items():
        for strand,q in (("+",s),("-",rc(s))):
            L=len(q)
            for i in range(-L+20,len(c)-19):
                m=0;run=0;mr=0;ov=0
                for j in range(L):
                    k=i+j
                    if 0<=k<len(c):
                        ov+=1
                        if c[k]==q[j]: m+=1;run+=1;mr=max(mr,run)
                        else: run=0
                    else: run=0
                key=(mr,m)
                if best is None or key>best[0]: best=(key,cn,strand,i,ov,L)
    (mr,m),cn,strand,i,ov,L=best
    print(sn,"len",L,"best contig",cn,strand,"pos",i,"overlap",ov,"matches",m,"longest exact run",mr)
