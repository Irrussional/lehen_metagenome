"""Tree inputs. 3d: all 174 HydDB group 3d references + the 8 Synergistota 3d large subunits; outgroup = the
group 3c large subunits of the cohort (methanogens, Petrotoga). 4d: all 33 HydDB group 4d references + the 7
Synergistota 4d large subunits (Aminithiophilus trimmed to residues 145-548, the part homologous to the other
large subunits; residues 1-144 are the fused K18017-type subunit); outgroup = the cohort's group 4e large
subunits that carry both ligand motifs. Tip names: Q_<label> for cohort proteins, R_<genus_species>_<acc> for references."""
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
