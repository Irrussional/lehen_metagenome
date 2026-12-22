"""Hydrogenase group of every HydDB profile hit in the 49 MAGs, from its best BLASTP hit among the HydDB references.
Run from this folder after 00_search.sh. Output: data/hyddb_calls_49.tsv, one row per protein"""
import csv, re
D = "."
names = dict(l.rstrip("\n").split("\t") for l in open(f"{D}/data/mags_49.tsv"))
idmap = dict(l.rstrip("\n").split("\t") for l in open(f"{D}/work/hyddb_idmap.tsv"))
seqs, hdr, cur = {}, {}, None
for l in open(f"{D}/work/proteins_49.faa"):
    if l[0] == ">":
        cur = l[1:].split()[0]; hdr[cur] = l[1:].strip(); seqs[cur] = []
    else: seqs[cur].append(l.strip())
seqs = {k: "".join(v).rstrip("*") for k, v in seqs.items()}
hmm = {}
for l in open(f"{D}/work/hyddb_hmm.tbl"):
    if l[0] == "#": continue
    f = l.split(); q, cl, ev, sc = f[0], f[2], float(f[4]), float(f[5])
    cut = {"NiFe": 34.5, "FeFe": 15.9, "Fe": 54.4}[cl]
    if sc >= cut and (q not in hmm or sc > hmm[q][1]): hmm[q] = (cl, sc, ev)
top = {}
for l in open(f"{D}/work/hmm_hits_vs_hyddb.tsv"):
    f = l.rstrip("\n").split("\t")
    if f[0] in top: continue
    top[f[0]] = f
def motifs(s):
    n = s[:150]; c = s[-120:]
    nm = [m.start() + 1 for m in re.finditer(r"(?=C..C)", n)]
    cm = re.search(r"[DE].C..C..[HR]", c)
    return ";".join(f"{p}:{n[p-1:p+3]}" for p in nm), (cm.group(0) + "@" + str(len(s) - 120 + cm.start() + 1)) if cm else ""
rows = []
for q, (cl, sc, ev) in hmm.items():
    mag, orf = q.split("|", 1)
    h = hdr[q].split(" # ")
    start, end, strand = h[1], h[2], h[3]
    t = top.get(q)
    if t:
        ref = idmap[t[1]]; grp = ref.split("|")[2].replace("_", " ")
        cov_q = (int(t[7]) - int(t[6]) + 1) / int(t[4]); cov_s = (int(t[9]) - int(t[8]) + 1) / int(t[5])
        bl = [ref, grp, t[2], f"{cov_q:.2f}", f"{cov_s:.2f}", t[10], t[11]]
    else: bl = ["", "no BLAST hit", "", "", "", "", ""]
    nm, cm = motifs(seqs[q])
    contig = orf.rsplit("_", 1)[0]
    rows.append([mag, names[mag], contig, orf, start, end, strand, len(seqs[q]), cl, sc, ev] + bl + [nm, cm])
rows.sort(key=lambda r: (r[1], r[8], r[12]))
with open(f"{D}/data/hyddb_calls_49.tsv", "w", newline="") as o:
    w = csv.writer(o, delimiter="\t")
    w.writerow(["mag_id", "name", "contig", "orf", "start", "end", "strand", "aa", "hmm_class", "hmm_bits", "hmm_evalue",
                "hyddb_top_ref", "hyddb_group", "pident", "qcov", "scov", "blast_evalue", "blast_bits", "Nterm_CxxC", "Cterm_DxCxxCxxH"])
    w.writerows(rows)
print(len(rows))
