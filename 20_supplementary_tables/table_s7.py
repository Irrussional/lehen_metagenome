"""Table S8: genes above the KofamScan threshold of each KO in 13 MAGs, from the output of annotate_49.sh.

'b' marks a glycine reductase gene found only below the threshold, at E <= 1e-5. The column Cluster lists the contig
and the gene numbers where thl, hbd, crt, bcd, etfB, etfA, atoD and atoA are within 16 genes of each other.
Run from the root of the repository.
  ANNOT    output folder of annotate_49.sh
  GENOMES  folder of the 49 final MAG FASTA files
Output: 20_supplementary_tables/table_s7.tsv
"""
import collections, csv, os
ROOT = os.environ.get("LEHEN_ROOT", ".")
ANNOT = os.environ.get("ANNOT", f"{ROOT}/3_AZA_Final/34_clean49f_annotation_2026-12-09")
GENOMES = os.environ.get("GENOMES", f"{ROOT}/3_AZA_Final/01_ensemble_binning/_curation_clean49f_2026-12-08/genomes_clean49g")
KOFAM = os.environ.get("KOFAM_TARGET", f"{ANNOT}/kofam/all49_target.tsv")
OUT = "20_supplementary_tables/table_s7.tsv"
NAMES = ["Acetomicrobium sp002385485", "Aminithiophilus sp016756725", "Aminivibrio sp016756745", "Aminivibrio sp009929115",
         "Thermovirga lienii", "UBA1876 sp003446665", "Thermosynergistes sp001508935", "Moorella sp003116935", "JANQEZ01",
         "Acetoanaerobium noterae", "Oleispirillum sp900079695", "JAAYFZ01", "Arachnia"]
KO = {"grdA": ["K10670"], "grdE": ["K10671"], "grdB": ["K10672"], "grdC": ["K21577"], "grdD": ["K21576"],
      "selD": ["K01008"], "selA": ["K01042"], "selB": ["K03833"], "ackA": ["K00925"], "acdA": ["K01905"], "acdB": ["K22224"],
      "aor": ["K03738"], "adh": ["K00001", "K13953", "K13954", "K18857", "K04022", "K08325"], "adhE": ["K04072"],
      "aldDH": ["K04073", "K00132"], "thl": ["K00626"], "hbd": ["K00074"], "crt": ["K01715"], "bcd": ["K00248"],
      "etfB": ["K03521"], "etfA": ["K03522"], "atoD": ["K01034"], "atoA": ["K01035"]}
GROUPS = [["grdA", "grdE", "grdB", "grdC", "grdD"], ["selD", "selA", "selB"], ["ackA", "acdA", "acdB"],
          ["aor", "adh", "adhE", "aldDH"], ["thl", "hbd", "crt", "bcd", "etfB", "etfA", "atoD", "atoA"]]
ko2t = {k: t for t, ks in KO.items() for k in ks}
tsv = lambda f: list(csv.DictReader(open(f, encoding="utf-8"), delimiter="\t"))
ra = {r["display_name"]: r for r in tsv("12_read_mapping_and_MAG_abundance_estimation/ra_49/per_MAG_RA_49.tsv")}
mags = {os.path.basename(f)[:-3] for f in os.listdir(GENOMES) if f.endswith(".fa")}
assert len(mags) == 49

hits, below = collections.defaultdict(list), collections.defaultdict(set)
for line in open(KOFAM, encoding="utf-8"):
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    if f[2] not in ko2t:
        continue
    mag, pid = f[1].split("~", 1)
    if f[0] == "*":
        hits[(mag, ko2t[f[2]])].append(pid)
    elif float(f[5]) <= 1e-5:
        below[mag].add(ko2t[f[2]])

def cluster(m, need, window=16):
    """Shortest stretch of one contig, at most `window` genes long, with every gene in `need`."""
    by = collections.defaultdict(lambda: collections.defaultdict(list))
    for t in need:
        for pid in hits.get((m, t), []):
            contig, n = pid.rsplit("_", 1)
            by[contig][t].append(int(n))
    best = None
    for c, d in by.items():
        if not all(t in d for t in need):
            continue
        ns = sorted(n for t in need for n in d[t])
        for i in range(len(ns)):
            for j in range(i, len(ns)):
                if ns[j] - ns[i] <= window and all(any(ns[i] <= n <= ns[j] for n in d[t]) for t in need):
                    if best is None or ns[j] - ns[i] < best[1]:
                        best = (c, ns[j] - ns[i], ns[i], ns[j])
    return f"{best[0]}, genes {best[2]}-{best[3]}" if best else "-"

def cell(m, group):
    return ",".join(f"{len(hits.get((m, t), []))}{'b' if t.startswith('grd') and not hits.get((m, t)) and t in below[m] else ''}"
                    for t in group)

def ra_cell(r):
    return " / ".join("n.d." if float(r[f"{t}_cov"]) < 0.10 else "<0.01" if float(r[f"{t}_RA"]) < 0.005
                      else "%.2f" % float(r[f"{t}_RA"]) for t in ("T1c", "T2", "T3", "T4"))

with open(OUT, "w", encoding="utf-8", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["MAG", "RA (%) T1 / T2 / T3 / T4"] + [", ".join(g) for g in GROUPS] + ["Cluster"])
    for n in NAMES:
        m = ra[n]["mag_id"]
        assert m in mags, n
        w.writerow([n, ra_cell(ra[n])] + [cell(m, g) for g in GROUPS] + [cluster(m, GROUPS[4])])
print(f"wrote {OUT}: {len(NAMES)} MAGs")
