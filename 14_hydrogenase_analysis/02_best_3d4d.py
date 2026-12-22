"""Best BLASTP hit of every HydDB profile hit among the 207 references of groups 3d and 4d, with its best hit among all
HydDB references. Run from this folder after 00_search.sh. Output: data/best_3d4d_hit_per_protein.tsv"""
import csv, re
grp = lambda h: re.search(r"\[(NiFe|FeFe|Fe)\]_Group_\w+", h).group(0) if re.search(r"\[(NiFe|FeFe|Fe)\]_Group_\w+", h) else h
idmap = dict(l.rstrip("\n").split("\t") for l in open("work/hyddb_idmap.tsv"))
names = dict(l.rstrip("\n").split("\t") for l in open("data/mags_49.tsv"))
best = {}
for l in open("work/hmm_hits_vs_3d4d.tsv"):
    f = l.rstrip("\n").split("\t"); g = "3d" if "Group_3d" in idmap[f[1]] else "4d"
    if (f[0], g) not in best or float(f[11]) > float(best[(f[0], g)][11]): best[(f[0], g)] = f
syn = {"Acetomicrobium sp002385485", "Aminithiophilus sp016756725", "Aminivibrio sp009929115", "Aminivibrio sp016756745",
       "Thermosynergistes sp001508935", "Thermovirga lienii", "UBA1876 sp003446665"}
top = {}
for l in open("work/hmm_hits_vs_hyddb.tsv"):
    f = l.split("\t"); top.setdefault(f[0], (grp(idmap[f[1]]), float(f[11]), float(f[2])))
rows = []
for (q, g), f in best.items():
    m = q.split("|")[0]; t = top.get(q, ("none", 0, 0))
    rows.append([names[m], q.split("|")[1], f[4], g, idmap[f[1]], f[2], f"{int(f[3])/int(f[4]):.2f}", f[10], f[11], t[0], t[1], t[2], names[m] in syn])
rows.sort(key=lambda r: (r[3], -float(r[8])))
with open("data/best_3d4d_hit_per_protein.tsv", "w", newline="") as o:
    w = csv.writer(o, delimiter="\t")
    w.writerow(["name", "orf", "aa", "group_tested", "best_ref", "pident", "aln_frac_of_query", "evalue", "bits",
                "overall_top_group", "overall_top_bits", "overall_top_pident", "synergistota"]); w.writerows(rows)
for g in ("3d", "4d"):
    print(g, "best non-Synergistota hits:")
    for r in [r for r in rows if r[3] == g and not r[12]][:6]: print("  ", r[0], r[1], r[2], "aa", r[5], "%id", r[8], "bits; its own top:", r[9], r[10], "bits", r[11], "%id")
