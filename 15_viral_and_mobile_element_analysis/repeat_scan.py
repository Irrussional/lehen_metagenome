import os
import re, sys, collections
BASE = (os.environ.get("LEHEN_ROOT", ".") + "/")
files = {
 "0026A_spades": BASE+"3_AZA_Final/01_ensemble_binning/binning_0026A_spades/contigs_1kb.fa",
 "0026A_megahit": BASE+"3_AZA_Final/00_assemblies/megahit_0026A/0026A-T3.fa",
 "0031A_spades": BASE+"3_AZA_Final/01_ensemble_binning/binning_0031A_spades/contigs_1kb.fa",
 "0031A_megahit": BASE+"3_AZA_Final/00_assemblies/megahit_0031A/0031A-T4.fa",
 "0012A_spades": BASE+"3_AZA_Final/01_ensemble_binning/binning_0012A_spades/contigs_1kb.fa",
 "0012A_megahit": BASE+"3_AZA_Final/00_assemblies/megahit_0012A/0012A-T2.fa",
 "0039A_megahit": BASE+"3_AZA_Final/00_assemblies/megahit_0039A/0039A-T1c.fa",
}
if len(sys.argv)>1: files={k:v for k,v in files.items() if k in sys.argv[1:]}
IB  = "ATTCGCGAGCAAGATCCATTAAAACAAGGATTGAAAC"
IIIB= "ATTCGTGAGCAAGATCCACTAAAACAAGGATTGAAAC"
comp = str.maketrans("ACGTN","TGCAN")
rc = lambda s: s.translate(comp)[::-1]
L = len(IB)
core20_IB = IB[8:28]; core20_IIIB = IIIB[8:28]
seeds = [IB[:14], IIIB[:14], IB[-14:], IB[11:25], IIIB[11:25]]
def ham(a,b): return sum(x!=y for x,y in zip(a,b))
def reads(p):
    n=None; s=[]
    for line in open(p):
        if line[0]=='>':
            if n: yield n,''.join(s)
            n=line[1:].split()[0]; s=[]
        else: s.append(line.strip())
    if n: yield n,''.join(s)
print("core20 I-B", core20_IB, "core20 III-B", core20_IIIB)
for lab,p in files.items():
    res = collections.defaultdict(list); exact_full=0; exact20=0
    for n,s in reads(p):
        s=s.upper()
        for strand,seq in (("+",s),("-",rc(s))):
            exact_full += seq.count(IB)+seq.count(IIIB)
            exact20 += seq.count(core20_IB)+seq.count(core20_IIIB)
            starts=set()
            for sd in seeds:
                off = IB.find(sd) if sd in IB else IIIB.find(sd)
                for m in re.finditer(sd, seq):
                    st=m.start()-off
                    if 0<=st<=len(seq)-L: starts.add(st)
            for st in sorted(starts):
                w=seq[st:st+L]; d=min(ham(w,IB),ham(w,IIIB))
                if d<=8: res[n].append((strand,st,d,ham(w,IB),ham(w,IIIB),w))
    print(f"\n=== {lab}: exact 37-mer hits={exact_full}, exact 20-mer core hits={exact20}, contigs with repeat-like windows (<=8 mm)={len(res)}")
    for n,h in sorted(res.items(), key=lambda x:-len(x[1])):
        ds=[x[2] for x in h]; ib=sum(1 for x in h if x[3]<x[4]); iiib=sum(1 for x in h if x[4]<x[3])
        print(f"  {n}\trepeats={len(h)}\tmin_mm={min(ds)}\tmedian_mm={sorted(ds)[len(ds)//2]}\tcloser_IB={ib}\tcloser_IIIB={iiib}\tstrand={h[0][0]}\tfirst={h[0][1]}\texample={h[0][5]}")
