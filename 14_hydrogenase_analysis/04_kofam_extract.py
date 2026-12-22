"""Best KO of every gene of the 49 MAGs, marked when it is above the threshold of the KO.
Run from this folder. Output: work/kofam_best_per_gene_49.tsv"""
import csv, os
K = os.environ["KOFAM_FULL"]   # KofamScan output with all hits
mags = set(l.split("\t")[0] for l in open("data/mags_49.tsv"))
best = {}
for l in open(K):
    if l[0] == "#": continue
    f = l.rstrip("\n").split("\t")
    star, gene, ko, thr, sc, ev, de = f[0], f[1], f[2], f[3], f[4], f[5], f[6]
    mag = gene.split("~")[0]
    if mag not in mags: continue
    sc = float(sc); thr = float(thr) if thr not in ("-", "") else None
    passed = thr is not None and sc >= thr
    if gene not in best or sc > best[gene][3]:
        best[gene] = (mag, gene.split("~")[1], ko, sc, thr, ev, passed, de.strip('"'))
with open("work/kofam_best_per_gene_49.tsv", "w", newline="") as o:
    w = csv.writer(o, delimiter="\t"); w.writerow(["mag_id", "orf", "ko", "score", "threshold", "evalue", "passes", "definition"])
    for v in best.values(): w.writerow(v)
print(len(best))
