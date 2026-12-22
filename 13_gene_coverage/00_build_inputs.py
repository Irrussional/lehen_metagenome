import csv, os, re, shutil, collections

ROOT = os.environ.get("LEHEN_ROOT", ".")
C = f"{ROOT}/3_AZA_Final/07_gene_centric_diffabund/catalogue_4asm"
IN5 = f"{ROOT}/1_AZA_new/5_Abundance-weighed_KO_profiles_T1_vs_T2"
D39 = f"{ROOT}/3_AZA_Final/07_gene_centric_diffabund/dram_0039A_annotation/working_dir/JMF-2412-08-0039A_spades_scaffolds_1000bp/tmp"
ASM = f"{ROOT}/2_JMF_analyses/DRAM/dram_assembly/ASSEMBLY"
MAGS = f"{ROOT}/3_AZA_Final/01_ensemble_binning/_augmented_catalog/multibin_v5"
TP = {"0039A": "T1", "0012A": "T2", "0026A": "T3", "0031A": "T4"}
EXPECT = {"0039A": 115247, "0012A": 70396, "0026A": 22554, "0031A": 38562}
OLD = ("0012A", "0026A", "0031A")
PRE = {s: f"JMF-2412-08-{s}_spades_scaffolds_1000bp_" for s in TP}

for d in ("assemblies", "binned", "logs"):
    os.makedirs(f"{C}/{d}", exist_ok=True)

rows = {}
for l in open(f"{D39}/genes.faa"):
    if l[0] != ">":
        continue
    p = [x.strip() for x in l[1:].split("#")]
    name = p[0]
    partial = re.search(r"partial=(\d\d)", p[4])
    rows[f"0039A__{name}"] = ("0039A", name.rsplit("_", 1)[0], int(p[1]), int(p[2]),
                              "+" if p[3] == "1" else "-", partial.group(1) if partial else "NA")

for l in open(f"{IN5}/genes_5assemblies.gff"):
    if l[0] == "#":
        continue
    f = l.rstrip("\n").split("\t")
    if len(f) < 9 or f[2] != "CDS":
        continue
    m = re.match(r"JMF-2412-08-(\d{4}A)_spades_scaffolds_1000bp_(.*)", f[0])
    if not m or m.group(1) not in OLD:
        continue
    s = m.group(1)
    gid = re.search(r"ID=([^;]+)", f[8]).group(1)[len(PRE[s]):]
    partial = re.search(r"partial=(\d\d)", f[8])
    rows[f"{s}__{gid}"] = (s, m.group(2), int(f[3]), int(f[4]), f[6], partial.group(1) if partial else "NA")

n = collections.Counter(v[0] for v in rows.values())
assert dict(n) == EXPECT, f"gene counts {dict(n)} != {EXPECT}"

def keep39(raw):
    return f"0039A__{raw}"

def keep_old(raw):
    for s in OLD:
        if raw.startswith(PRE[s]):
            return f"{s}__{raw[len(PRE[s]):]}"
    return None

for out, ext39, ext5, strip in (("proteins.faa", "genes.faa", "genes_5assemblies.faa", True),
                                ("genes.fna", "genes.fna", "genes_5assemblies.fna", False)):
    tmp = f"{C}/{out}.tmp"
    with open(tmp, "w") as o:
        for path, keep in ((f"{D39}/{ext39}", keep39), (f"{IN5}/{ext5}", keep_old)):
            name, buf = None, []
            for l in open(path):
                if l[0] == ">":
                    if name:
                        seq = "".join(buf)
                        o.write(f">{name}\n{seq.rstrip('*') if strip else seq}\n")
                    name, buf = keep(l[1:].split()[0]), []
                elif name:
                    buf.append(l.strip())
            if name:
                seq = "".join(buf)
                o.write(f">{name}\n{seq.rstrip('*') if strip else seq}\n")
    names = [l[1:].strip() for l in open(tmp) if l[0] == ">"]
    assert len(names) == len(set(names)), f"{out}: duplicate names"
    assert set(names) == set(rows), f"{out}: names differ from coordinate table ({len(set(names) ^ set(rows))})"
    os.replace(tmp, f"{C}/{out}")
    print(f"{out}: {len(names)} sequences")

with open(f"{C}/genes.tsv", "w") as o:
    o.write("gene_id\tsample\ttimepoint\tcontig\tstart\tend\tstrand\tpartial\n")
    for g, (s, c, a, b, st, pa) in rows.items():
        o.write(f"{g}\t{s}\t{TP[s]}\t{c}\t{a}\t{b}\t{st}\t{pa}\n")

shutil.copyfile(f"{D39}/filtered_fasta.fa", f"{C}/assemblies/0039A.fasta")
asm_path = {"0039A": f"{C}/assemblies/0039A.fasta"}
asm_path.update({s: f"{ASM}/JMF-2412-08-{s}_spades_scaffolds_1000bp.fasta" for s in OLD})
for s, p in asm_path.items():
    heads = {l[1:].split()[0] for l in open(p) if l[0] == ">"}
    need = {v[1] for v in rows.values() if v[0] == s}
    missing = need - heads
    assert not missing, f"{s}: {len(missing)} gene contigs absent from assembly, e.g. {sorted(missing)[:3]}"
    print(f"{s} ({TP[s]}): {n[s]} genes on {len(need)} contigs; assembly {len(heads)} contigs")

print("BUILD_OK")
