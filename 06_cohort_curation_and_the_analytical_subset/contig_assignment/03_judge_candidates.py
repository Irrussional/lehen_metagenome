"""Composition and relatedness of unbinned contigs that track one MAG by depth (unbinned_tracking.tsv).

Step 'extract': write the candidate contig sequences (candidates.fna).
Step 'judge'  : read minimap2 -x asm20 alignments of the candidates against the MAG reference
                (04_map_candidates.sh) and decide; writes candidates_judged.tsv.
A candidate is accepted as missing sequence of its MAG when
  (1) its depth tracks exactly one MAG, whose calibrated precision is >= 0.9;
  (2) its tetranucleotide distance to the MAG centroid is within the 95th percentile of the MAG's own
      contigs >= 2 kb, and its GC is within the MAG's own 2.5th-97.5th percentile range;
  (3) no more than 10 % of it aligns to any bin at 80-95 % identity (which would mark a related
      genome, not the same population); a candidate rejected on this ground alone whose related bins all
      lie outside the 49 MAGs is admitted in ../curation/08_condition_ii_cohort.py;
  (4) it comes from the assembly the MAG was binned from (only such contigs can be added to it).
Run from the working folder of the assignment: python 03_judge_candidates.py extract|judge
"""
import collections, itertools, math, os, sys
import numpy as np

HERE = os.getcwd()
ROOT = os.environ.get("LEHEN_ROOT", ".")
GUILDS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "10_metabolic_guild_assignment", "guild_calls_49.tsv")
ASM = {"0039A": f"{ROOT}/3_AZA_Final/07_gene_centric_diffabund/catalogue_4asm/assemblies/0039A.fasta"}
for s in ("0012A", "0026A", "0031A"):
    ASM[s] = f"{ROOT}/2_JMF_analyses/DRAM/dram_assembly/ASSEMBLY/JMF-2412-08-{s}_spades_scaffolds_1000bp.fasta"
MAGS = os.path.join(HERE, "mags.fna")


def read_fasta(path, keep=None):
    seqs, name, buf = {}, None, []
    for line in open(path):
        if line.startswith(">"):
            if name is not None and (keep is None or name in keep):
                seqs[name] = "".join(buf)
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if name is not None and (keep is None or name in keep):
        seqs[name] = "".join(buf)
    return seqs


rows = [l.rstrip("\n").split("\t") for l in open(os.path.join(HERE, "unbinned_tracking.tsv"))]
head, rows = rows[0], rows[1:]
H = {h: i for i, h in enumerate(head)}
cand = [r for r in rows if r[H["n_mag_hits"]] == "1"]

if sys.argv[1] == "extract":
    with open(os.path.join(HERE, "candidates.fna"), "w") as o:
        for s in ASM:
            want = {r[H["contig"]] for r in cand if r[H["assembly"]] == s}
            for n, sq in read_fasta(ASM[s], want).items():
                o.write(f">{s}|{n}\n{sq}\n")
    print("candidates written:", len(cand))
    sys.exit()

# ---- composition --------------------------------------------------------------------
LUT = np.full(256, 4, dtype=np.int8)
for i, b in enumerate("ACGT"):
    LUT[ord(b)] = i; LUT[ord(b.lower())] = i
kmers = ["".join(p) for p in itertools.product("ACGT", repeat=4)]
comp = str.maketrans("ACGT", "TGCA")
canon = sorted({min(k, k.translate(comp)[::-1]) for k in kmers})
cidx = {k: i for i, k in enumerate(canon)}
k2c = np.array([cidx[min(k, k.translate(comp)[::-1])] for k in kmers])


def tnf(seq):
    a = LUT[np.frombuffer(seq.encode(), dtype=np.uint8)].astype(np.int64)
    if len(a) < 4:
        return None
    w = np.lib.stride_tricks.sliding_window_view(a, 4)
    ok = (w < 4).all(axis=1)
    idx = (w[ok] * np.array([64, 16, 4, 1])).sum(axis=1)
    v = np.bincount(k2c[idx], minlength=len(canon)).astype(float) + 0.5
    return v / v.sum()


def gc(seq):
    s = seq.upper()
    at = s.count("A") + s.count("T"); g = s.count("G") + s.count("C")
    return g / max(1, at + g)


mags_needed = {r[H["best_mag"]] for r in cand}
magseq = collections.defaultdict(dict)
for n, sq in read_fasta(MAGS).items():
    m, c = n.split("|", 1)
    if m in mags_needed and len(sq) >= 2000:
        magseq[m][c] = sq
ref = {}
for m, d in magseq.items():
    V = np.array([tnf(s) for s in d.values()])
    cen = V.mean(axis=0)
    dist = np.sqrt(((V - cen) ** 2).sum(axis=1))
    g = np.array([gc(s) for s in d.values()])
    ref[m] = (cen, np.percentile(dist, 95), np.percentile(g, 2.5), np.percentile(g, 97.5), len(d),
              sum(len(s) for s in magseq[m].values()))

cseq = read_fasta(os.path.join(HERE, "candidates.fna"))

# ---- relatedness from asm20 alignments --------------------------------------------------
related = collections.defaultdict(lambda: collections.defaultdict(list))   # contig -> mag -> intervals
for line in open(os.path.join(HERE, "candidates_vs_mags_asm20.paf")):
    f = line.split("\t")
    ident = int(f[9]) / int(f[10])
    if 0.80 <= ident < 0.95:
        related[f[0]][f[5].split("|")[0]].append((int(f[2]), int(f[3])))


def cover(iv, L):
    tot, cur = 0, None
    for a, b in sorted(iv):
        if cur and a <= cur[1]:
            cur[1] = max(cur[1], b)
        else:
            if cur:
                tot += cur[1] - cur[0]
            cur = [a, b]
    return (tot + (cur[1] - cur[0] if cur else 0)) / L


out = open(os.path.join(HERE, "candidates_judged.tsv"), "w")
out.write("\t".join(head + ["tnf_dist", "tnf_p95_mag", "gc", "gc_lo", "gc_hi", "rel_frac_max", "rel_mag",
                            "same_assembly", "verdict"]) + "\n")
summary = collections.defaultdict(lambda: collections.Counter())
for r in cand:
    s, c, m = r[H["assembly"]], r[H["contig"]], r[H["best_mag"]]
    key = f"{s}|{c}"
    sq = cseq[key]; L = len(sq)
    cen, p95, glo, ghi, nref, mlen = ref[m]
    d = float(np.sqrt(((tnf(sq) - cen) ** 2).sum()))
    g = gc(sq)
    rel = {mm: cover(iv, L) for mm, iv in related.get(key, {}).items()}
    relm, relf = max(rel.items(), key=lambda x: x[1]) if rel else ("", 0.0)
    prec = float(r[H["mag_precision"]]) if r[H["mag_precision"]] != "nan" else 0
    same = m.startswith(s + "__")
    reasons = []
    if prec < 0.9: reasons.append("low_precision")
    if d > p95: reasons.append("tnf")
    if not (glo <= g <= ghi): reasons.append("gc")
    if relf > 0.10: reasons.append("related_genome")
    verdict = "accept" if not reasons else "reject:" + ",".join(reasons)
    if verdict == "accept" and not same:
        verdict = "accept_other_assembly"
    summary[m][verdict.split(":")[0]] += 1
    summary[m]["bp_" + verdict.split(":")[0]] += L
    out.write("\t".join(r + [f"{d:.4f}", f"{p95:.4f}", f"{g:.3f}", f"{glo:.3f}", f"{ghi:.3f}", f"{relf:.2f}",
                             relm, str(same), verdict]) + "\n")
out.close()

names = {}
for line in open(GUILDS, encoding="utf-8"):
    f = line.rstrip("\n").split("\t"); names[f[0]] = f[1]
print("MAG\tMAG_kb\taccept(n,kb)\taccept_other_asm(n,kb)\treject(n,kb)")
for m, cnt in sorted(summary.items(), key=lambda x: -x[1]["bp_accept"]):
    print(f"{names.get(m, m)}\t{ref[m][5] / 1000:.0f}\t{cnt['accept']},{cnt['bp_accept'] / 1000:.0f}\t"
          f"{cnt['accept_other_assembly']},{cnt['bp_accept_other_assembly'] / 1000:.0f}\t"
          f"{cnt['reject']},{cnt['bp_reject'] / 1000:.0f}")
