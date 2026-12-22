import csv
import os
import sys

ids_f, gdir, checkm_f, guild_f, ra_f, out_f = sys.argv[1:7]
ids = [l.strip() for l in open(ids_f) if l.strip()]
assert len(ids) == 49
tsv = lambda f: list(csv.DictReader(open(f, encoding="utf-8"), delimiter="\t"))
q = {r["Name"]: r for r in tsv(checkm_f)}
guild = {r["mag_id"]: r for r in tsv(guild_f)}
ra = {r["mag_id"]: r for r in tsv(ra_f)}
fam = {m: [x[3:] for x in guild[m]["gtdb_full"].split(";") if x.startswith("f__")][0] or "-" for m in ids}
TP = ("T1c", "T2", "T3", "T4")

def cell(r):
    out = []
    for t in TP:
        cov, a = float(r[f"{t}_cov"]), float(r[f"{t}_RA"])
        out.append("n.d." if cov < 0.10 else "<0.01" if a < 0.005 else "%.2f" % a)
    return " / ".join(out)

def stats(path):
    n = size = 0
    for line in open(path):
        if line.startswith(">"):
            n += 1
        else:
            size += len(line.strip())
    return n, size

rows = []
for m in ids:
    n, size = stats(os.path.join(gdir, f"{m}.fa"))
    rows.append([m, ra[m]["display_name"], fam[m], "%.1f" % float(q[m]["Completeness"]),
                 "%.1f" % float(q[m]["Contamination"]), "%.2f" % (size / 1e6), str(n),
                 guild[m]["guild"] + (" (mtaB)" if guild[m]["subguild"] == "methanol-handling" else ""), cell(ra[m]),
                 max(float(ra[m][f"{t}_RA"]) for t in TP)])
ORDER = ["Hydrogenotrophic methanogen", "Methylotrophic methanogen", "Versatile methanogen", "Homoacetogen",
         "Syntrophic butyrate oxidiser", "Sulfate/sulfur respirer", "Fermenter", "No guild assigned"]
rows.sort(key=lambda r: (ORDER.index(guild[r[0]]["guild"]), -r[9]))
with open(out_f, "w", encoding="utf-8", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["mag_id", "MAG", "family_GTDB_r226", "completeness_pct", "contamination_pct", "size_Mb", "contigs",
                "guild", "RA_pct_T1_T2_T3_T4"])
    w.writerows(r[:9] for r in rows)
print(f"wrote {out_f}: {len(rows)} rows")
