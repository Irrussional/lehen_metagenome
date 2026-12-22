import collections, math, os, statistics
CAT = (os.environ.get("LEHEN_ROOT", ".") + "/3_AZA_Final/07_gene_centric_diffabund/catalogue_4asm")
HERE = os.path.dirname(os.path.abspath(__file__))
BIN = "0039A__spades_metabat2__bin.33"
SUS = ["NODE_6370_length_2550_cov_6.418036", "NODE_4101_length_4619_cov_6.636941", "NODE_4502_length_4048_cov_6.484097"]
rep_of = dict(l.rstrip("\n").split("\t")[::-1] for l in open(os.path.join(CAT, "genes95_cluster.tsv")))
depth = {}
with open(os.path.join(CAT, "gene_coverage_4asm_id95_T1-0003A.tsv")) as fh:
    h = fh.readline().rstrip("\n").split("\t"); mc = [i for i, x in enumerate(h) if x.endswith(" Mean")]
    for l in fh:
        f = l.rstrip("\n").split("\t"); depth[f[0]] = [float(f[i]) for i in mc]
genes_of = collections.defaultdict(list)
with open(os.path.join(CAT, "genes.tsv")) as fh:
    fh.readline()
    for l in fh:
        g, s, tp, c = l.split("\t")[:4]; genes_of[(s, c)].append(g)
def prof(gs):
    ds = [depth[rep_of[g]] for g in gs if g in rep_of and rep_of[g] in depth]
    return ([statistics.median(d[t] for d in ds) for t in range(4)] if ds else None), len(ds)
def fasta(p):
    d, n = {}, None
    for l in open(p):
        if l.startswith(">"): n = l[1:].split()[0]; d[n] = []
        else: d[n].append(l.strip())
    return {k: "".join(v) for k, v in d.items()}
gcf = lambda s: (s.count("G") + s.count("C")) / max(1, len(s))
mag = fasta((os.environ.get("LEHEN_ROOT", ".") + "/3_AZA_Final/01_ensemble_binning/_augmented_catalog/_clean49_remap/genomes_clean49d/%s.fa") % BIN)
own = [g for c in mag for g in genes_of.get(("0039A", c), [])]
op, n = prof(own)
gcs = sorted(gcf(s) for s in mag.values() if len(s) >= 2000)
print("Arachnia: %d contigs, %d catalogue genes; median depth T1-T4 %s; GC 2.5-97.5%% %.3f-%.3f" %
      (len(mag), n, "/".join("%.2f" % x for x in op), gcs[int(.025 * len(gcs))], gcs[int(.975 * len(gcs)) - 1]))
donors = collections.Counter()
for l in open(os.path.join(HERE, "dmnd_best2.tsv")):
    f = l.split("\t")
    if f[1] == "Archaea" and any(s in f[2] for s in SUS): donors[f[3].split("~")[0]] += 1
print("archaeal best-hit bins of the suspect genes:", dict(donors))
for s in SUS:
    cp, k = prof(genes_of.get(("0039A", s), []))
    r = [math.log2((a + .5) / (b + .5)) for a, b in zip(cp, op)] if cp else None
    print(s, "genes", k, "depth", "/".join("%.2f" % x for x in cp) if cp else "-", "log2 vs Arachnia",
          "/".join("%.2f" % x for x in r) if r else "-", "GC %.3f" % gcf(mag[s]))
for d in donors:
    dm = fasta((os.environ.get("LEHEN_ROOT", ".") + "/3_AZA_Final/01_ensemble_binning/_augmented_catalog/_clean49_remap/genomes_clean49d/%s.fa") % d) \
        if os.path.exists((os.environ.get("LEHEN_ROOT", ".") + "/3_AZA_Final/01_ensemble_binning/_augmented_catalog/_clean49_remap/genomes_clean49d/%s.fa") % d) else {}
    asm = d.split("__")[0]
    dp, dn = prof([g for c in dm for g in genes_of.get((asm, c), [])])
    dg = statistics.median(gcf(x) for x in dm.values()) if dm else float("nan")
    print("donor", d, "genes", dn, "depth", "/".join("%.2f" % x for x in dp) if dp else "-", "median GC %.3f" % dg)
