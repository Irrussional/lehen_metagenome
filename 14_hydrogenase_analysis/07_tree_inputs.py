"""Sequences for the trees of the group 3d and 4d large subunits.

  3d  174 HydDB references and 8 Synergistota subunits; outgroup: group 3c subunits of the 49 MAGs
  4d  33 HydDB references and 7 Synergistota subunits; outgroup: group 4e subunits of the 49 MAGs with both motifs
The Aminithiophilus 4d protein is a fusion. Its residues 1-144 are homologous to K18017 and are cut, and residues
145-548 are kept. Names: Q_ Synergistota, O_ outgroup, R_ HydDB reference.
Run from this folder. Output: trees/nife3d.faa, trees/nife4d.faa
"""
import csv, os, re
names = dict(l.rstrip("\n").split("\t") for l in open("data/mags_49.tsv"))
seq, cur = {}, None
for l in open("work/proteins_49.faa"):
    if l[0] == ">": cur = l[1:].split()[0]; seq[cur] = []
    else: seq[cur].append(l.strip())
seq = {k: "".join(v).rstrip("*") for k, v in seq.items()}
ref, cur = {}, None
for l in open(os.environ["HYDDB_FAA"]):
    if l[0] == ">": cur = l[1:].strip(); ref[cur] = []
    else: ref[cur].append(l.strip())
ref = {k: "".join(v).replace("-", "").rstrip("*") for k, v in ref.items()}
rows = list(csv.DictReader(open("data/hyddb_calls_49.tsv"), delimiter="\t"))
safe = lambda s: re.sub(r"[^A-Za-z0-9]+", "_", s).strip("_")
def write(group, out_groups, path, minlen=300):
    n = 0; seen = {}
    with open(path, "w") as o:
        for h, s in ref.items():
            if f"Group_{group}" in h:
                acc, sp = h.split("|")[0], h.split("|")[1]
                o.write(f">R_{safe(sp)}_{safe(acc)}\n{s}\n"); n += 1
        for r in rows:
            g = r["hyddb_group"].split()[-1]
            if g == group or (g in out_groups and int(r["aa"]) >= minlen and r["Nterm_CxxC"] and r["Cterm_DxCxxCxxH"]):
                s = seq[r["mag_id"] + "|" + r["orf"]]
                tag = "Q" if g == group else "O"
                lab = safe(r["name"]) + ("_copy2" if r["orf"] == "k141_4320_63" else "") + f"_{g}"
                if r["orf"] == "k141_24015_12": s = s[144:]
                seen[lab] = seen.get(lab, 0) + 1
                if seen[lab] > 1: lab += f"_{seen[lab]}"
                o.write(f">{tag}_{lab}\n{s}\n"); n += 1
    print(path, n)
write("3d", {"3c"}, "trees/nife3d.faa")
write("4d", {"4e"}, "trees/nife4d.faa")
