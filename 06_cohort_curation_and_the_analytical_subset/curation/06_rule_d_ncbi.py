"""Rule (d) of the curation: contigs flagged as primate by the NCBI foreign contamination screen.

The screen flagged contigs of the T1 assemblies (0039A). Their names in the deposit are translated to assembly names
with the contig maps and matched to the union reference. A contig that the screen trimmed is removed whole.
NCBI_DIR: folder with assemblies/ (contig maps) and contamination/ (FixedForeignContaminations reports).
Run from the curation working folder. Output: ncbi/ncbi_flagged_all.tsv, ncbi/ncbi_primate_contigs.tsv
"""
import csv, os, re, collections
O = os.getcwd()
N = os.environ["NCBI_DIR"]
os.makedirs(f"{O}/ncbi", exist_ok=True)
flag = []
for asm in ("MEGAHIT", "metaSPAdes"):
    cmap = {}
    for l in open(f"{N}/assemblies/LESP001A_T1_0039A_{asm}_contig_map.tsv"):
        f = l.rstrip("\n").split("\t"); cmap[f[0]] = f[1].split()[0]
    mode = None
    for l in open(f"{N}/contamination/FixedForeignContaminations_LESP001A_T1_0039A_{asm}.txt"):
        s = l.strip()
        if s.startswith("Trim:"): mode = "trim"; continue
        if s.startswith("Exclude:"): mode = "exclude"; continue
        m = re.match(r"(T1_\S+_c\d+)\s+(\d+)\s+(.*)$", s)
        if m and mode:
            parts = m.group(3).split()
            flag.append(dict(assembly=asm, deposit=m.group(1), contig=cmap[m.group(1)], length=int(m.group(2)), action=mode,
                             span=parts[0] if mode == "trim" else "", source=parts[-1]))
print(collections.Counter((f["assembly"], f["action"], f["source"]) for f in flag))
union = set()
for l in open(f"{O}/union_ref/union_ref.fa"):
    if l.startswith(">"): union.add(l[1:].strip())
cand = {r["ref_name"]: r["best_mag"] for r in csv.DictReader(open(f"{O}/union_ref/accepted.tsv"), delimiter="\t")}
# In the 0039A MAGs, contig names start with k141_ (MEGAHIT) or NODE_ (metaSPAdes).
by_name = collections.defaultdict(list)
for k in union:
    if k.startswith("cand|"):
        _, asm, c = k.split("|", 2)
        if asm == "0039A": by_name[("metaSPAdes", c)].append((cand[k], f"{asm}_{c}_assigned"))
    else:
        m, c = k.split("|", 1)
        if m.startswith("0039A__megahit"): by_name[("MEGAHIT", c)].append((m, c))
        elif m.startswith("0039A__spades"): by_name[("metaSPAdes", c)].append((m, c))
hits = []
with open(f"{O}/ncbi/ncbi_flagged_all.tsv", "w", newline="\n") as o:
    o.write("assembly\tdeposit_name\tcontig\tlength\taction\tspan\tsource\tmag\n")
    for f in flag:
        ms = by_name.get((f["assembly"], f["contig"]), [])
        o.write("\t".join(str(f[k]) for k in ("assembly", "deposit", "contig", "length", "action", "span", "source")) + "\t" + ";".join(m for m, _ in ms) + "\n")
        for m, c in ms: hits.append((m, c, f["length"], f["action"], f["source"]))
with open(f"{O}/ncbi/ncbi_primate_contigs.tsv", "w", newline="\n") as o:
    o.write("mag\tcontig\tlength\taction\tsource\n")
    for h in hits: o.write("\t".join(map(str, h)) + "\n")
print(len(hits), "flagged contigs in MAGs,", sum(h[2] for h in hits), "bp")
for m, n in collections.Counter(h[0] for h in hits).items(): print(m, n, sum(h[2] for h in hits if h[0] == m))
