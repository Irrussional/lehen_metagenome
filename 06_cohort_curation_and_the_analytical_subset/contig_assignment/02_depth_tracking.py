"""Unbinned contigs (>= 2 kb) whose read-depth profile tracks a MAG across T1-T4.

Depth: gene catalogue (4 assemblies, genes clustered at 95 % nt identity), CoverM mean depth of each
representative gene in libraries 0003A (T1), 0012A (T2), 0026A (T3), 0031A (T4). A contig's profile is
the median over its genes; a MAG's profile is the median over genes on catalogue contigs assigned to it.
Contig -> MAG assignment: minimap2 alignments (>= 95 % identity) of each assembly against the cleaned MAGs
(01_map_assemblies.sh);
a contig is assigned to the MAG covering most of it, and counts as unbinned if < 10 % is covered by any bin.
Tracking criterion is calibrated on binned contigs of known MAG before it is applied to unbinned ones.
Run from the working folder of the assignment; writes unbinned_tracking.tsv.
"""
import collections, math, os, re, statistics, sys

ROOT = os.environ.get("LEHEN_ROOT", ".")
CAT = f"{ROOT}/3_AZA_Final/07_gene_centric_diffabund/catalogue_4asm"
GUILDS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "10_metabolic_guild_assignment", "guild_calls_49.tsv")
HERE = os.getcwd()
SAMPLES = ("0039A", "0012A", "0026A", "0031A")
EXCLUDED = {"0039A__spades_maxbin2__bin.019", "0031A__megahit_concoct__33", "0039A__spades_concoct__68",
            "0039A__spades_concoct__1", "0039A__spades_concoct__6"}   # the five MAGs excluded as contaminants
MERGE = {"0039A__spades_maxbin2__bin.013": None}   # Proteiniphilum bin.013 = same population as bin.006
MINLEN = 2000


def clen(c):
    m = re.search(r"length_(\d+)", c)
    return int(m.group(1))


# ---- contig -> MAG from PAF ----------------------------------------------------
cov = collections.defaultdict(lambda: collections.defaultdict(list))   # (s,contig) -> mag -> intervals
for s in SAMPLES:
    for line in open(os.path.join(HERE, "paf", f"{s}.paf")):
        f = line.split("\t")
        if int(f[9]) / int(f[10]) < 0.95:
            continue
        mag = f[5].split("|")[0]
        cov[(s, f[0])][mag].append((int(f[2]), int(f[3])))


def merged_len(iv):
    tot, cur = 0, None
    for a, b in sorted(iv):
        if cur and a <= cur[1]:
            cur[1] = max(cur[1], b)
        else:
            if cur:
                tot += cur[1] - cur[0]
            cur = [a, b]
    return tot + (cur[1] - cur[0] if cur else 0)


assign, binned_frac = {}, {}
for key, d in cov.items():
    L = clen(key[1])
    allv = [iv for m, ivs in d.items() for iv in ivs]
    binned_frac[key] = merged_len(allv) / L
    best = max(d, key=lambda m: merged_len(d[m]))
    if merged_len(d[best]) / L >= 0.5:
        assign[key] = best

# ---- gene -> rep -> depth -------------------------------------------------------
rep_of = {}
for line in open(os.path.join(CAT, "genes95_cluster.tsv")):
    r, m = line.rstrip("\n").split("\t")
    rep_of[m] = r
depth = {}
with open(os.path.join(CAT, "gene_coverage_4asm_id95_T1-0003A.tsv")) as fh:
    head = fh.readline().rstrip("\n").split("\t")
    mean_cols = [i for i, h in enumerate(head) if h.endswith(" Mean")]
    assert len(mean_cols) == 4, head
    for line in fh:
        f = line.rstrip("\n").split("\t")
        depth[f[0]] = [float(f[i]) for i in mean_cols]

genes_of = collections.defaultdict(list)
with open(os.path.join(CAT, "genes.tsv")) as fh:
    fh.readline()
    for line in fh:
        g, s, tp, c = line.split("\t")[:4]
        genes_of[(s, c)].append(g)


def profile(genes):
    ds = [depth[rep_of[g]] for g in genes if g in rep_of and rep_of[g] in depth]
    if not ds:
        return None, 0
    return [statistics.median(d[t] for d in ds) for t in range(4)], len(ds)


# ---- MAG profiles ------------------------------------------------------------------
mag_genes = collections.defaultdict(list)
for key, mag in assign.items():
    if mag in EXCLUDED:
        continue
    mag = "0039A__spades_maxbin2__bin.006" if mag == "0039A__spades_maxbin2__bin.013" else mag
    mag_genes[mag].extend(genes_of.get(key, []))
magprof = {m: profile(g)[0] for m, g in mag_genes.items() if len(g) >= 50}

names = {}
for line in open(GUILDS, encoding="utf-8"):
    f = line.rstrip("\n").split("\t")
    names[f[0]] = f[1]

EPS = 0.5


def lr(a, b):
    return [math.log2((x + EPS) / (y + EPS)) for x, y in zip(a, b)]


def tracks(cp, mp, shape_tol, level_tol):
    r = lr(cp, mp)
    # ignore timepoints where both are below 2x depth (Poisson noise); they agree by being near zero
    use = [i for i in range(4) if max(cp[i], mp[i]) >= 2]
    if len(use) < 3:
        return False, None
    med = statistics.median(r[i] for i in use)
    dev = max(abs(r[i] - med) for i in use)
    return (abs(med) <= level_tol and dev <= shape_tol), (med, dev)


def dyn_range(p):
    return math.log2((max(p) + EPS) / (min(p) + EPS))


# ---- calibration on binned contigs >= 2 kb ---------------------------------------
params = [(0.4, 1.0), (0.6, 1.0), (0.8, 1.0)]
calib = {}
binned_keys = [k for k, m in assign.items() if m not in EXCLUDED and clen(k[1]) >= MINLEN
               and binned_frac.get(k, 0) >= 0.9]
for st, lt in params:
    n = hit_true = unique_true = 0
    per_mag = collections.Counter(); per_mag_ok = collections.Counter()
    for k in binned_keys:
        true = assign[k]
        true = "0039A__spades_maxbin2__bin.006" if true == "0039A__spades_maxbin2__bin.013" else true
        if true not in magprof:
            continue
        cp, ng = profile(genes_of.get(k, []))
        if cp is None or ng < 2:
            continue
        hits = [m for m, mp in magprof.items() if tracks(cp, mp, st, lt)[0]]
        n += 1
        for m in hits:
            per_mag[m] += 1
            if m == true:
                per_mag_ok[m] += 1
        if true in hits:
            hit_true += 1
            if len(hits) == 1:
                unique_true += 1
    calib[(st, lt)] = (per_mag, per_mag_ok)
    print(f"calibration shape<={st} level<={lt}: {n} binned contigs; true MAG among hits {hit_true / n:.2f}; "
          f"true MAG the only hit {unique_true / n:.2f}")

ST, LT = 0.6, 1.0
per_mag, per_mag_ok = calib[(ST, LT)]

# ---- unbinned contigs ---------------------------------------------------------------
out = []
all_keys = set(genes_of)
for k in all_keys:
    s, c = k
    L = clen(c)
    if L < MINLEN or binned_frac.get(k, 0) >= 0.1:
        continue
    cp, ng = profile(genes_of[k])
    if cp is None or ng < 2:
        continue
    hits = []
    for m, mp in magprof.items():
        ok, st = tracks(cp, mp, ST, LT)
        if ok:
            prec = per_mag_ok[m] / per_mag[m] if per_mag[m] else float("nan")
            hits.append((st[1], m, st[0], prec))
    if hits:
        hits.sort()
        out.append((s, c, L, ng, cp, hits))

with open(os.path.join(HERE, "unbinned_tracking.tsv"), "w") as o:
    o.write("assembly\tcontig\tlength\tn_genes\tdepth_T1\tdepth_T2\tdepth_T3\tdepth_T4\tn_mag_hits\t"
            "best_mag\tbest_name\tlog2_level\tshape_dev\tmag_precision\tmag_dynamic_range_log2\tother_hits\n")
    for s, c, L, ng, cp, hits in sorted(out, key=lambda x: (x[5][0][1], -x[2])):
        dev, m, lev, prec = hits[0]
        o.write(f"{s}\t{c}\t{L}\t{ng}\t" + "\t".join(f"{x:.2f}" for x in cp) +
                f"\t{len(hits)}\t{m}\t{names.get(m, m)}\t{lev:.2f}\t{dev:.2f}\t{prec:.2f}\t"
                f"{dyn_range(magprof[m]):.1f}\t" + ";".join(names.get(h[1], h[1]) for h in hits[1:]) + "\n")

n_unb = sum(1 for k in all_keys if clen(k[1]) >= MINLEN and binned_frac.get(k, 0) < 0.1)
print(f"unbinned contigs >= {MINLEN} bp with >= 2 genes scanned: {n_unb}; tracking at least one MAG: {len(out)}")
uniq = [x for x in out if len(x[5]) == 1]
print(f"  tracking exactly one MAG: {len(uniq)}")
by = collections.Counter(names.get(x[5][0][1], x[5][0][1]) for x in uniq)
bp = collections.Counter()
for x in uniq:
    bp[names.get(x[5][0][1], x[5][0][1])] += x[2]
for m, n in by.most_common():
    mm = [k for k, v in names.items() if v == m]
    prec = per_mag_ok[mm[0]] / per_mag[mm[0]] if mm and per_mag[mm[0]] else float("nan")
    print(f"  {m}: {n} contigs, {bp[m] / 1000:.0f} kb; calibrated precision {prec:.2f}; "
          f"MAG dynamic range {dyn_range(magprof[mm[0]]) if mm else float('nan'):.1f} log2")
