"""Build the curated set of 49 MAGs (genomes_curated/). Order of operations:
 0. start: the 49 cleaned MAGs (build_genome_set_49.py) without the 21 contigs suffixed _added
 1. assignment: the 78 unbinned contigs accepted by the contig assignment (../contig_assignment; same assembly)
 2. rule (c): the three Thermacetogenium CODH/ACS contigs (k141_15370, k141_3434 from sister bin 0031A__megahit_concoct__17,
    k141_18680 moved from Syntrophaceticus); an addition already present (>= 95 % of it aligned at >= 99 % identity) is skipped
 3. rule (a): read-depth discordance (per-contig CoverM trimmed mean 10-90, libraries 0003A, 0012A, 0026A, 0031A):
    among the libraries in which the MAG median is >= 5, a contig is removed when its ratio to the MAG median is
    >= 0.3 in at least one and < 0.05 in at least one, and no library falls between 0.05 and 0.3
 4. rule (b): rrna/rule_b_decisions.tsv (remove == True)
 5. rule (d): NCBI foreign-contamination (primate) contigs, list in ncbi/ncbi_primate_contigs.tsv (mag, contig); skipped
    with a warning when the list is absent
Every action is logged in CURATION_LOG.tsv. Names: a contig keeps its MAG-local name; an added candidate is named
<assembly>_<contig>_assigned. Run from the curation working folder, after 01 to 06; minimap2 on the PATH.
"""
import csv, os, statistics, collections, hashlib, subprocess, sys

B = f"{os.environ.get('LEHEN_ROOT', '.')}/3_AZA_Final/01_ensemble_binning"
O = os.getcwd()
D = os.environ.get("CLEANED", f"{B}/_augmented_catalog/_clean49_remap/genomes_clean49d")
SISTER = f"{B}/binning_0031A_megahit/concoct_bins/17.fa"
DST = f"{O}/genomes_curated"
LIBS = ("0003A", "0012A", "0026A", "0031A")
TH, SY = "0031A__megahit_metabat2__bin.1", "0031A__megahit_concoct__34"


def read(p):
    d, k = {}, None
    for l in open(p):
        if l.startswith(">"): k = l[1:].split()[0]; d[k] = []
        else: d[k].append(l.strip())
    return {k: "".join(v) for k, v in d.items()}


log = []
mags = {}
for f in sorted(os.listdir(D)):
    m = f[:-3]; g = read(f"{D}/{f}")
    for c in [c for c in g if c.endswith("_added")]:
        log.append((m, "remove", c, len(g[c]), "0", "earlier addition; replaced by the contig assignment"))
        del g[c]
    mags[m] = g
assert len(mags) == 49 and sum(1 for r in log if r[1] == "remove") == 21
ref_of = {}   # (mag, contig name in genome) -> name in union_ref (for coverage)
for m, g in mags.items():
    for c in g: ref_of[(m, c)] = f"{m}|{c}"

# 1. assignment
union = read(f"{O}/union_ref/union_ref.fa")
for r in csv.DictReader(open(f"{O}/union_ref/accepted.tsv"), delimiter="\t"):
    _, asm, c = r["ref_name"].split("|", 2); m = r["best_mag"]; n = f"{asm}_{c}_assigned"
    assert m in mags, m
    mags[m][n] = union[r["ref_name"]]; ref_of[(m, n)] = r["ref_name"]
    log.append((m, "add", n, len(mags[m][n]), "1", "unbinned contig assigned (same assembly)"))

# 2. rule (c), with a duplicate check against what step 1 may have added
cur_c = read(SISTER)
adds = {"k141_15370": cur_c["k141_15370"], "k141_3434": cur_c["k141_3434"], "k141_18680": mags[SY]["k141_18680"]}
tmp = f"{O}/rule_c_dupcheck"; os.makedirs(tmp, exist_ok=True)
with open(f"{tmp}/adds.fa", "w") as o:
    for k, s in adds.items(): o.write(f">{k}\n{s}\n")
with open(f"{tmp}/th.fa", "w") as o:
    for k, s in mags[TH].items(): o.write(f">{k}\n{s}\n")
paf = subprocess.run(["minimap2", "-c", "-x", "asm5", f"{tmp}/th.fa", f"{tmp}/adds.fa"],
                     capture_output=True, text=True, check=True).stdout
covd = collections.defaultdict(int)
for l in paf.splitlines():
    f = l.split("\t")
    if int(f[9]) / int(f[10]) >= 0.99: covd[f[0]] = max(covd[f[0]], int(f[3]) - int(f[2]))
for k, s in adds.items():
    if covd[k] >= 0.95 * len(s):
        log.append((TH, "skip-add", k, len(s), "c", "already present after the assignment"))
        continue
    mags[TH][k] = s; ref_of[(TH, k)] = f"{SY}|{k}" if k == "k141_18680" else f"{TH}|{k}"
    log.append((TH, "add", k, len(s), "c", "CODH/ACS contig"))
del mags[SY]["k141_18680"]
log.append((SY, "remove", "k141_18680", len(adds["k141_18680"]), "c", "moved to Thermacetogenium"))

# 3. rule (a)
cov = {}
for i, L in enumerate(LIBS):
    with open(f"{O}/contig_cov/{L}.tsv") as fh:
        h = fh.readline().rstrip("\n").split("\t"); j = [n for n, x in enumerate(h) if x.endswith("Trimmed Mean")][0]
        for l in fh:
            f = l.rstrip("\n").split("\t"); cov.setdefault(f[0], [0.0] * 4)[i] = float(f[j])
rows_a = []
for m, g in mags.items():
    med = [statistics.median(cov[ref_of[(m, c)]][i] for c in g) for i in range(4)]
    use = [i for i in range(4) if med[i] >= 5]
    for c in list(g):
        r = [cov[ref_of[(m, c)]][i] / med[i] for i in use]
        pres = [x for x in r if x >= 0.3]; absn = [x for x in r if x < 0.05]; mid = [x for x in r if 0.05 <= x < 0.3]
        if pres and absn and not mid:
            rows_a.append((m, c, len(g[c]), *[round(cov[ref_of[(m, c)]][i] / med[i], 3) if med[i] else "" for i in range(4)]))
            log.append((m, "remove", c, len(g.pop(c)), "a", "read-depth discordance; ratios T1-T4 " +
                        ",".join(f"{cov[ref_of[(m, c)]][i] / med[i]:.3f}" if med[i] else "na" for i in range(4))))
with open(f"{O}/rule_a_removed.tsv", "w", newline="\n") as o:
    o.write("mag\tcontig\tlength\tratio_T1\tratio_T2\tratio_T3\tratio_T4\n")
    for r in rows_a: o.write("\t".join(map(str, r)) + "\n")

# 4. rule (b)
for r in csv.DictReader(open(f"{O}/rrna/rule_b_decisions.tsv"), delimiter="\t"):
    if r["remove"] == "True":
        m, c = r["contig"].split("|", 1) if not r["contig"].startswith("cand|") else (r["mag"], None)
        assert c is not None
        if c in mags[m]:
            log.append((m, "remove", c, len(mags[m].pop(c)), "b", f"rRNA contig; 16S order {r['silva_order']}, GTDB order {r['gtdb_order']}; GC outside rRNA {r['gc_non_rrna']}"))
        else:
            log.append((m, "skip-remove", c, 0, "b", "already removed by an earlier rule"))

# 5. rule (d)
dl = f"{O}/ncbi/ncbi_primate_contigs.tsv"
if os.path.exists(dl):
    for r in csv.DictReader(open(dl), delimiter="\t"):
        m, c = r["mag"], r["contig"]
        if c in mags[m]:
            log.append((m, "remove", c, len(mags[m].pop(c)), "d", "NCBI foreign contamination screen: primates"))
        else:
            log.append((m, "skip-remove", c, 0, "d", "already removed by an earlier rule"))
else:
    print("WARNING: rule (d) list absent; the curated set is not final", file=sys.stderr)

os.makedirs(DST, exist_ok=True)
for m, g in mags.items():
    with open(f"{DST}/{m}.fa", "w", newline="\n") as o:
        for k, s in g.items(): o.write(f">{k}\n" + "\n".join(s[i:i + 80] for i in range(0, len(s), 80)) + "\n")
with open(f"{O}/CURATION_LOG.tsv", "w", newline="\n") as o:
    o.write("mag\taction\tcontig\tlength_bp\trule\tnote\n")
    for r in log: o.write("\t".join(map(str, r)) + "\n")
with open(f"{O}/genomes_curated.md5", "w", newline="\n") as o:
    for f in sorted(os.listdir(DST)):
        o.write(f"{hashlib.md5(open(f'{DST}/{f}', 'rb').read()).hexdigest()}  {f}\n")
s = collections.Counter((r[4], r[1]) for r in log)
bp = collections.Counter()
for r in log: bp[(r[4], r[1])] += int(r[3])
for k in sorted(s): print(k, s[k], "contigs", bp[k], "bp", len({r[0] for r in log if (r[4], r[1]) == k}), "MAGs")
