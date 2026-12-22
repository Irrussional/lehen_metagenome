import os,sys
R=(os.environ.get("LEHEN_ROOT", ".") + "/3_AZA_Final/01_ensemble_binning/")
sp={"C28_sp1":"GATTCCTAAGGACTTCATTCATACCCTCCAACCAAG","C29_sp7":"ATCATTCACACTGAAGCTATGGATCATTACTGGAAAC","C29_sp9":"TATTCTGTGTTATGTATACTAGATACGATGAACAACG"}
rc=lambda s:s[::-1].translate(str.maketrans("ACGT","TGCA"))
pats={k:(v,rc(v)) for k,v in sp.items()}
for d in sorted(os.listdir(R)):
    if not d.startswith("binning_"): continue
    f=R+d+"/contigs_1kb.fa"
    if not os.path.exists(f): continue
    name=None;seq=[]
    def chk(name,seq):
        s="".join(seq).upper()
        for k,(a,b) in pats.items():
            if a in s or b in s: print(d,k,name)
    for l in open(f):
        if l.startswith(">"):
            if name: chk(name,seq)
            name=l[1:].split()[0];seq=[]
        else: seq.append(l.strip())
    if name: chk(name,seq)
