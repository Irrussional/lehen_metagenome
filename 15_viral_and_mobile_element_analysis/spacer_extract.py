import os
import re, collections
BASE=(os.environ.get("LEHEN_ROOT", ".") + "/3_AZA_Final/")
files={"T2sp":BASE+"01_ensemble_binning/binning_0012A_spades/contigs_1kb.fa","T3sp":BASE+"01_ensemble_binning/binning_0026A_spades/contigs_1kb.fa","T4sp":BASE+"01_ensemble_binning/binning_0031A_spades/contigs_1kb.fa",
       "T2mh":BASE+"00_assemblies/megahit_0012A/0012A-T2.fa","T3mh":BASE+"00_assemblies/megahit_0026A/0026A-T3.fa","T4mh":BASE+"00_assemblies/megahit_0031A/0031A-T4.fa"}
IB="ATTCGCGAGCAAGATCCATTAAAACAAGGATTGAAAC"; IIIB="ATTCGTGAGCAAGATCCACTAAAACAAGGATTGAAAC"
comp=str.maketrans("ACGTN","TGCAN"); rc=lambda s:s.translate(comp)[::-1]
pat=re.compile(r"(?=([ACGT]{8}GCAAGATCC[ACGT]{2}TAAAACAAGGATTGAAAC))")
ham=lambda a,b:sum(x!=y for x,y in zip(a,b))
def reads(p):
    n=None;s=[]
    for l in open(p):
        if l[0]=='>':
            if n: yield n,''.join(s)
            n=l[1:].split()[0]; s=[]
        else: s.append(l.strip())
    if n: yield n,''.join(s)
out=open("mazei_type_spacers.fa","w"); summ=collections.Counter(); uniq=set()
for lab,p in files.items():
    for n,s in reads(p):
        s=s.upper()
        for strand,seq in (("+",s),("-",rc(s))):
            pos=[m.start() for m in pat.finditer(seq)]
            if len(pos)<3: continue
            typ="IB" if sum(ham(seq[x:x+37],IB)<ham(seq[x:x+37],IIIB) for x in pos)>len(pos)/2 else "IIIB"
            k=0
            for a,b in zip(pos,pos[1:]):
                sp=seq[a+37:b]
                if 25<=len(sp)<=50:
                    k+=1; out.write(f">{lab}|{n.split('_cov')[0]}|{typ}|sp{k}\n{sp}\n"); uniq.add(sp)
            summ[(lab,typ)]+=k
print(summ); print("unique spacer sequences",len(uniq))
