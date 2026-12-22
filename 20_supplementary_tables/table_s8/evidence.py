"""Table S9, step 3: depth, composition, gene order and protein identity for the pta-ackA contig
0012A NODE_1726 (10,226 bp) assigned to Methanosarcina mazei (0012A__spades_metabat2__bin.25).

Depth: gene catalogue of the four SPAdes assemblies (3_AZA_Final/07_gene_centric_diffabund/catalogue_4asm; genes
clustered at 95 % nt identity; CoverM mean depth of each representative in 0003A (T1), 0012A, 0026A, 0031A). A
sequence's profile is the median over its genes' representatives. MAG profiles here use only the MAG's own 0012A
contigs (both bins come from the 0012A SPAdes assembly), unlike
06_cohort_curation_and_the_analytical_subset/contig_assignment/02_depth_tracking.py, which pools the four assemblies.
Composition: canonical tetranucleotide frequencies (136), Euclidean distance to the mean vector of the MAG's contigs
>= 2 kb; GC fraction.
"""
import collections, itertools, math, pathlib, re, statistics
import os
P = pathlib.Path(os.environ.get("LEHEN_ROOT", ".")) / "3_AZA_Final"
W = pathlib.Path(os.environ.get("S8_WORK", "s8_work"))
CAT = pathlib.Path(os.environ.get("CATALOGUE", P / "07_gene_centric_diffabund/catalogue_4asm"))
OUT = pathlib.Path(__file__).resolve().parent

def read(fp):
    seqs, h = {}, None
    for line in open(fp):
        if line.startswith(">"): h = line[1:].split()[0]; seqs[h] = []
        else: seqs[h].append(line.strip().upper())
    return {k: "".join(v) for k, v in seqs.items()}

comp = str.maketrans("ACGT", "TGCA")
kmers = sorted({min(k, k.translate(comp)[::-1]) for k in map("".join, itertools.product("ACGT", repeat=4))})
idx = {k: i for i, k in enumerate(kmers)}
def tnf(s):
    v = [0.0] * len(kmers)
    for i in range(len(s) - 3):
        k = s[i:i + 4]
        if set(k) <= set("ACGT"): v[idx[min(k, k.translate(comp)[::-1])]] += 1
    t = sum(v) or 1; return [x / t for x in v]
gc = lambda s: (s.count("G") + s.count("C")) / max(1, sum(s.count(c) for c in "ACGT"))
dist = lambda a, b: math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))
pct = lambda xs, q: sorted(xs)[min(len(xs) - 1, int(round(q / 100 * (len(xs) - 1))))]

node = read(W / "NODE_1726.fa"); nid, nseq = next(iter(node.items()))
mm = {k: v for k, v in read(W / "mazei_rest.fa").items() if len(v) >= 2000}
b13 = read(W / "bin013.fa")
cent = [statistics.mean(c) for c in zip(*[tnf(s) for s in mm.values()])]
dmm = [dist(tnf(s), cent) for s in mm.values()]
gmm = [gc(s) for s in mm.values()]
b13c = {k: v for k, v in b13.items() if len(v) >= 2000}
cent13 = [statistics.mean(c) for c in zip(*[tnf(s) for s in b13c.values()])]
L = [f"NODE_1726: {len(nseq)} bp, GC {gc(nseq):.3f}; TNF distance to M. mazei centroid {dist(tnf(nseq), cent):.4f}"
     f" (M. mazei contigs >= 2 kb, n={len(mm)}: median {statistics.median(dmm):.4f}, p95 {pct(dmm, 95):.4f});"
     f" M. mazei GC p2.5-p97.5 {pct(gmm, 2.5):.3f}-{pct(gmm, 97.5):.3f}, median {statistics.median(gmm):.3f};"
     f" TNF distance to bin.013 centroid {dist(tnf(nseq), cent13):.4f} (bin.013 GC median {statistics.median([gc(s) for s in b13c.values()]):.3f})"]

# ---- depth ------------------------------------------------------------------
genes_on = collections.defaultdict(list)
with open(CAT / "genes.tsv") as fh:
    fh.readline()
    for line in fh:
        f = line.split("\t"); genes_on[(f[1], f[3])].append(f[0])
rep = {}
for line in open(CAT / "genes95_cluster.tsv"):
    r, m = line.rstrip("\n").split("\t"); rep[m] = r
dep = {}
with open(CAT / "gene_coverage_4asm_id95_T1-0003A.tsv") as fh:
    cols = [i for i, h in enumerate(fh.readline().rstrip("\n").split("\t")) if h.endswith(" Mean")]
    for line in fh:
        f = line.rstrip("\n").split("\t"); dep[f[0]] = [float(f[i]) for i in cols]
def prof(sample, contigs):
    g = [dep[rep[x]] for c in contigs for x in genes_on.get((sample, c), []) if x in rep and rep[x] in dep]
    return (len(g), [statistics.median(col) for col in zip(*g)] if g else None)
strip = lambda c: re.sub(r"_added$", "", c)
fmt = lambda p: "n/a" if p[1] is None else f"{p[0]} genes: " + " / ".join(f"{x:.1f}" for x in p[1])

paf = [l.split("\t") for l in open(W / "NODE_1726_vs_bin013.paf")]
hits = sorted({f[5] for f in paf})
aln = collections.defaultdict(int)
for f in paf: aln[f[5]] += int(f[3]) - int(f[2])
idn = {f[5]: int(f[9]) / int(f[10]) for f in paf}
cov13 = sum(int(f[3]) - int(f[2]) for f in paf) / len(nseq)
L.append("")
L.append("Read depth, T1 (0003A) / T2 (0012A) / T3 (0026A) / T4 (0031A), median over catalogue genes:")
L.append(f"  NODE_1726 (contig)                       {fmt(prof('0012A', [strip(nid)]))}")
L.append(f"  M. mazei MAG, its 0012A contigs          {fmt(prof('0012A', [strip(k) for k in read(W / 'mazei_rest.fa')]))}")
L.append(f"  bin.013, all its contigs (Proteiniphilum) {fmt(prof('0012A', list(b13)))}")
for h in hits:
    L.append(f"  bin.013 fragment {h} ({len(b13[h])} bp; NODE_1726 aligned over {aln[h]} bp at {idn[h]*100:.1f} % id) {fmt(prof('0012A', [h]))}")
n186 = next(iter(read(W / "0026A_NODE_186.fa")))
L.append(f"  0026A {n186} (unbinned copy)  {fmt(prof('0026A', [n186]))}")
L.append(f"  share of NODE_1726 aligned to bin.013 (minimap2 asm20, summed alignment blocks): {cov13*100:.1f} %")
for t in ("0026A_NODE_186", "mazei_rest"):
    pp = [l.split("\t") for l in open(W / f"NODE_1726_vs_{t}.paf")]
    L.append(f"  NODE_1726 vs {t}: " + ("; ".join(f"{f[5][:40]} q{f[2]}-{f[3]} id {int(f[9])/int(f[10])*100:.1f} %" for f in pp) or "no alignment"))
for h in hits:
    L.append(f"  bin.013 fragment {h}: GC {gc(b13[h]):.3f}, TNF distance to M. mazei centroid {dist(tnf(b13[h]), cent):.4f}, to bin.013 centroid {dist(tnf(b13[h]), cent13):.4f}")

# ---- gene order and identity ---------------------------------------------------
ko = {}
for line in open(W / "locus_kofam.tsv"):
    if line.startswith("#"): continue
    f = line.rstrip("\n").split("\t")
    g, k, thr, sc, ev, de = f[1], f[2], f[3], float(f[4]), f[5], f[6]
    if g not in ko or sc > ko[g][2]: ko[g] = (k, thr, sc, f[0] == "*", de.strip('"'))
genes = []
for line in open(W / "locus_genes.gff"):
    if line.startswith("#"): continue
    f = line.split("\t")
    if len(f) < 9 or f[2] != "CDS": continue
    gid = f[0] + "_" + re.search(r"ID=\d+_(\d+)", f[8]).group(1)
    genes.append((f[0], int(f[3]), int(f[4]), f[6], gid))
L += ["", "Gene order (Prodigal -p meta; best KofamScan hit, * = above threshold):"]
for seq in [nid] + hits + [n186]:
    L.append(f"  {seq}:")
    for s, a, b, st, g in [x for x in genes if x[0] == seq]:
        k = ko.get(g)
        L.append(f"    {g.split('_')[-1]:>3} {a:>6}-{b:<6} {st} " + (f"{k[0]}{'*' if k[3] else ''} {k[2]:.1f}/{k[1]} {k[4][:60]}" if k else "-"))
bl = [l.split("\t") for l in open(W / "locus_allvsall.blastp")]
L += ["", "Pairwise blastp, NODE_1726 Pta/AckA/ACD against the other copies (pident, aligned length / query length):"]
mine = [g for s, a, b, st, g in genes if s == nid and ko.get(g) and ko[g][0] in ("K00625", "K13788", "K00925", "K01905", "K22224", "K24012")]
for g in mine:
    for f in bl:
        if f[0] == g and not f[1].startswith(nid.split("_length")[0] + "_length_10226"):
            L.append(f"  {ko[g][0]} {g.split('_')[-1]} vs {f[1][:55]}: {float(f[2]):.1f} % over {f[3]}/{f[4]} aa (bitscore {f[7].strip()})")
txt = "\n".join(L); (OUT / "table_s8_evidence.txt").write_text(txt, encoding="utf-8"); print(txt)
