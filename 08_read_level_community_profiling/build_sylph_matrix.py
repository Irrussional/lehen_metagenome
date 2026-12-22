import csv
import os
import sys

db = sys.argv[1]
files = {"T1c": "0003A", "T2": "0012A", "T3": "0026A", "T4": "0031A"}
prof = {}
for tp, s in files.items():
    d = {}
    for l in open(os.path.join(f"{db}_r226", f"taxprof_{s}.sylphmpa"), encoding="utf8"):
        if l.startswith("#") or l.startswith("clade_name"):
            continue
        p = l.rstrip("\n").split("\t")
        last = p[0].split("|")[-1]
        if last.startswith("s__") and "|t__" not in p[0]:
            d[last[3:]] = float(p[1])
    prof[tp] = d
species = sorted(set().union(*[set(v) for v in prof.values()]), key=lambda s: -sum(prof[t].get(s, 0) for t in prof))
with open(f"sylph_summary_{db}_r226_matrix.tsv", "w", encoding="utf8", newline="") as o:
    w = csv.writer(o, delimiter="\t")
    w.writerow(["species", "T1c", "T2", "T3", "T4"])
    for s in species:
        w.writerow([s] + [round(prof[t].get(s, 0.0), 4) for t in ("T1c", "T2", "T3", "T4")])
print(db, "species", len(species))
