import collections, os, re

ROOT = os.environ.get("LEHEN_ROOT", ".")
C = f"{ROOT}/3_AZA_Final/07_gene_centric_diffabund/catalogue_4asm"
OLD = f"{C}/_mixed_floor_2500bp"
D39 = f"{ROOT}/3_AZA_Final/07_gene_centric_diffabund/dram_0039A_annotation/working_dir/JMF-2412-08-0039A_spades_scaffolds_1000bp/tmp"
W = os.path.expanduser("~/catalogue_4asm_work/recall")
TP = {"0039A": "T1", "0012A": "T2", "0026A": "T3", "0031A": "T4"}
RECALLED = ("0012A", "0026A", "0031A")

def prodigal_faa_rows(path, sample):
    rows = {}
    for l in open(path):
        if l[0] != ">":
            continue
        p = [x.strip() for x in l[1:].split("#")]
        name = p[0]
        partial = re.search(r"partial=(\d\d)", p[4])
        rows[f"{sample}__{name}"] = (sample, name.rsplit("_", 1)[0], int(p[1]), int(p[2]),
                                     "+" if p[3] == "1" else "-", partial.group(1) if partial else "NA")
    return rows

rows = prodigal_faa_rows(f"{D39}/genes.faa", "0039A")
for s in RECALLED:
    rows.update(prodigal_faa_rows(f"{W}/{s}.faa", s))
n = collections.Counter(v[0] for v in rows.values())
assert n["0039A"] == 115247, f"0039A gene count changed: {n['0039A']}"
print("genes per sample:", dict(n), "total", sum(n.values()))

old = {}
with open(f"{OLD}/genes.tsv") as f:
    next(f)
    for l in f:
        g, s, _, c, a, b = l.split("\t")[:6]
        old[g] = (s, c, int(a), int(b))
reused = {g for g, (s, c, a, b) in old.items() if g in rows and rows[g][1:4] == (c, a, b)}
for s in TP:
    o = sum(1 for v in old.values() if v[0] == s)
    r = sum(1 for g in reused if old[g][0] == s)
    print(f"{s}: old genes {o}, unchanged {r}, rebuilt {n[s]}")
    assert r >= 0.99 * o, f"{s}: re-called genes do not reproduce the old calls"

sources = {"proteins.faa": [(f"{D39}/genes.faa", "0039A")] + [(f"{W}/{s}.faa", s) for s in RECALLED],
           "genes.fna": [(f"{D39}/genes.fna", "0039A")] + [(f"{W}/{s}.fna", s) for s in RECALLED]}
for out, srcs in sources.items():
    tmp = f"{C}/{out}.tmp"
    strip = out.endswith(".faa")
    with open(tmp, "w") as o:
        for path, sample in srcs:
            name, buf = None, []
            for l in open(path):
                if l[0] == ">":
                    if name:
                        seq = "".join(buf)
                        o.write(f">{name}\n{seq.rstrip('*') if strip else seq}\n")
                    name, buf = f"{sample}__{l[1:].split()[0]}", []
                elif name:
                    buf.append(l.strip())
            if name:
                seq = "".join(buf)
                o.write(f">{name}\n{seq.rstrip('*') if strip else seq}\n")
    names = [l[1:].strip() for l in open(tmp) if l[0] == ">"]
    assert len(names) == len(set(names)), f"{out}: duplicate names"
    assert set(names) == set(rows), f"{out}: names differ from the coordinate table"
    os.replace(tmp, f"{C}/{out}")
    print(f"{out}: {len(names)} sequences")

with open(f"{C}/genes.tsv", "w") as o:
    o.write("gene_id\tsample\ttimepoint\tcontig\tstart\tend\tstrand\tpartial\n")
    for g, (s, c, a, b, st, pa) in rows.items():
        o.write(f"{g}\t{s}\t{TP[s]}\t{c}\t{a}\t{b}\t{st}\t{pa}\n")

with open(f"{C}/kofam_reused_ids.txt", "w") as o:
    o.writelines(f"{g}\n" for g in sorted(reused))
todo = set(rows) - reused
print(f"KofamScan: {len(reused)} genes keep their result, {len(todo)} to annotate")
with open(f"{C}/proteins_new.faa", "w") as o:
    keep = False
    for l in open(f"{C}/proteins.faa"):
        if l[0] == ">":
            keep = l[1:].strip() in todo
        if keep:
            o.write(l)
print("REBUILD_OK")
