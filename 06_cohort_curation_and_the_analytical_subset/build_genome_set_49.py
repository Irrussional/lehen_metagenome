import csv
import hashlib
import os
import shutil
import sys

derep, asm_dir, ids_f, removal_f, added_f, out = sys.argv[1:7]
md5_f = sys.argv[7] if len(sys.argv) > 7 else None
UNCURATED = {"0039A__spades_concoct__23", "0039A__spades_metabat2__bin.33", "0012A__megahit_concoct__20"}
ids = [l.strip() for l in open(ids_f) if l.strip()]
assert len(ids) == 49

def read_fasta(path):
    recs, name, buf = [], None, []
    for line in open(path):
        if line.startswith(">"):
            if name is not None:
                recs.append((name, "".join(buf)))
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if name is not None:
        recs.append((name, "".join(buf)))
    return recs

remove = {}
for r in csv.DictReader(open(removal_f, encoding="utf-8"), delimiter="\t"):
    remove.setdefault(r["cid"].split("~")[0], set()).add(r["contig"])
added = {}
for r in csv.DictReader(open(added_f, encoding="utf-8"), delimiter="\t"):
    added.setdefault(r["mag_id"], []).append((r["assembly_sample"], r["contig"]))
need = {(s, c) for v in added.values() for s, c in v}
asm = {}
for s in {s for s, _ in need}:
    asm.update({(s, n): q for n, q in read_fasta(os.path.join(asm_dir, f"{s}.fa")) if (s, n) in need})
assert set(asm) == need, need - set(asm)

os.makedirs(out, exist_ok=True)
n_rem = n_add = 0
for b in ids:
    src = os.path.join(derep, f"{b}.fa")
    dst = os.path.join(out, f"{b}.fa")
    if b in UNCURATED:
        shutil.copyfile(src, dst)
        continue
    recs = read_fasta(src)
    drop = remove.get(b, set())
    assert drop <= {n for n, _ in recs}, b
    recs = [(n, q) for n, q in recs if n not in drop]
    recs += [(f"{c}_added", asm[(s, c)]) for s, c in added.get(b, [])]
    n_rem += len(drop)
    n_add += len(added.get(b, []))
    with open(dst, "w", newline="\n") as fh:
        for n, q in recs:
            fh.write(f">{n}\n" + "".join(q[i:i + 80] + "\n" for i in range(0, len(q), 80)))
print(f"49 MAGs written; {n_rem} contigs removed, {n_add} added")
if md5_f:
    want = {l.split()[1].lstrip("*"): l.split()[0] for l in open(md5_f) if l.strip()}
    got = {f"{b}.fa": hashlib.md5(open(os.path.join(out, f"{b}.fa"), "rb").read()).hexdigest() for b in ids}
    bad = sorted(k for k in want if want[k] != got.get(k))
    print("md5 identical to the deposited set:", len(want) - len(bad), "of", len(want), "; differ:", bad)
