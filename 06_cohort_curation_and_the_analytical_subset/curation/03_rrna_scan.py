"""Rule (b) inputs: rRNA genes (barrnap 0.9, kingdom by MAG domain) on every contig of the union reference
(01_union_reference.py), GC of each rRNA-carrying contig outside its rRNA genes, and the 16S genes written out for
SILVA classification (04_silva.R). Run from the curation working folder, with barrnap on the PATH.
"""
import csv, os, subprocess, collections

O = os.getcwd()
META = os.environ.get("LEHEN_ROOT", ".") + "/3_AZA_Final/01_ensemble_binning/_augmented_catalog/multibin_v5/INTEGRATED_METADATA_v5.tsv"
W = os.path.join(O, "rrna", "tmp"); os.makedirs(W, exist_ok=True)


def read(p):
    d, k = {}, None
    for l in open(p):
        if l.startswith(">"): k = l[1:].split()[0]; d[k] = []
        else: d[k].append(l.strip())
    return {k: "".join(v).upper() for k, v in d.items()}


gc = lambda s: (s.count("G") + s.count("C")) / max(1, sum(s.count(c) for c in "ACGT"))
recs = read(f"{O}/union_ref/union_ref.fa")
cand = {r["ref_name"]: r["best_mag"] for r in csv.DictReader(open(f"{O}/union_ref/accepted.tsv"), delimiter="\t")}
mag_of = {k: (cand[k] if k.startswith("cand|") else k.split("|")[0]) for k in recs}
dom = {}
for r in csv.DictReader(open(META), delimiter="\t"):
    dom[r["bin"]] = "arc" if r["gtdbtk_classification"].startswith("d__Archaea") else "bac"
fam = {}
for r in csv.DictReader(open(META), delimiter="\t"):
    f = [x for x in r["gtdbtk_classification"].split(";") if x.startswith("f__")]
    fam[r["bin"]] = f[0][3:] if f else ""
mags = sorted(set(mag_of.values()))
missing = [m for m in mags if m not in dom]
assert not missing, missing
maggc = {m: gc("".join(s for k, s in recs.items() if mag_of[k] == m)) for m in mags}

hits = collections.defaultdict(list)
for kingdom in ("bac", "arc"):
    fa = f"{W}/{kingdom}.fa"
    with open(fa, "w") as o:
        for k, s in recs.items():
            if dom[mag_of[k]] == kingdom: o.write(f">{k}\n{s}\n")
    gff = subprocess.run(["barrnap", "--kingdom", kingdom, "--threads", "16", "--quiet", fa], capture_output=True, text=True, check=True).stdout
    for l in gff.splitlines():
        if l.startswith("#"): continue
        f = l.split("\t")
        hits[f[0]].append((int(f[3]), int(f[4]), f[6], f[8].split(";")[0].replace("Name=", "")))

rows = []
with open(f"{O}/rrna/16S_genes.fa", "w") as o16:
    for k, hs in sorted(hits.items()):
        s = recs[k]; mask = [True] * len(s)
        for a, b, strand, name in hs:
            for i in range(a - 1, b): mask[i] = False
        rest = "".join(c for c, m in zip(s, mask) if m)
        m = mag_of[k]
        genes = ",".join(sorted({h[3] for h in hs}))
        r = dict(contig=k, mag=m, gtdb_family=fam.get(m, ""), length=len(s), rrna_genes=genes,
                 non_rrna_bp=len(rest), gc_non_rrna=round(gc(rest), 4) if len(rest) >= 500 else "",
                 mag_gc=round(maggc[m], 4),
                 dgc_pp=round(100 * (gc(rest) - maggc[m]), 2) if len(rest) >= 500 else "")
        rows.append(r)
        for i, (a, b, strand, name) in enumerate(hs):
            if name.startswith("16S"):
                seq = s[a - 1:b]
                if strand == "-":
                    seq = seq[::-1].translate(str.maketrans("ACGTN", "TGCAN"))
                o16.write(f">{k}#{i}\n{seq}\n")
with open(f"{O}/rrna/rrna_contigs.tsv", "w", newline="\n") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(rows)
print(len(rows), "rRNA-carrying contigs;", sum(1 for r in rows if r["dgc_pp"] != "" and abs(r["dgc_pp"]) > 2.5), "with |dGC| > 2.5 pp")
