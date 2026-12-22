"""Genes within 15 positions of every group 3d and 4d hydrogenase large subunit, with Prodigal coordinates and best KO.
Run from this folder after 01_classify.py and 04_kofam_extract.py. Output: data/loci_3d_4d_synergistota.tsv"""
import csv
N = 15
names = dict(l.rstrip("\n").split("\t") for l in open("data/mags_49.tsv"))
ko = {(r["mag_id"], r["orf"]): r for r in csv.DictReader(open("work/kofam_best_per_gene_49.tsv"), delimiter="\t")}
hyd = {(r["mag_id"], r["orf"]): r for r in csv.DictReader(open("data/hyddb_calls_49.tsv"), delimiter="\t")}
genes = {}
for l in open("work/proteins_49.faa"):
    if l[0] != ">": continue
    h = l[1:].strip().split(" # "); mag, orf = h[0].split("|", 1)
    contig, idx = orf.rsplit("_", 1)
    seqlen = None
    genes.setdefault((mag, contig), []).append((int(idx), orf, int(h[1]), int(h[2]), int(h[3])))
rows = []
for (mag, orf), r in hyd.items():
    if r["hyddb_group"] not in ("[NiFe] Group 3d", "[NiFe] Group 4d"): continue
    contig, idx = orf.rsplit("_", 1); idx = int(idx)
    gl = sorted(genes[(mag, contig)]); n_contig = len(gl)
    for g in gl:
        if abs(g[0] - idx) <= N:
            k = ko.get((mag, g[1]), {}); hh = hyd.get((mag, g[1]), {})
            rows.append([r["hyddb_group"].split()[-1], names[mag], contig, n_contig, g[0], g[0] - idx, g[2], g[3], g[4], (g[3] - g[2] + 1) // 3 - 1,
                         k.get("ko", ""), k.get("score", ""), k.get("threshold", ""), k.get("evalue", ""), k.get("passes", ""), k.get("definition", ""),
                         hh.get("hyddb_group", "")])
with open("data/loci_3d_4d_synergistota.tsv", "w", newline="") as o:
    w = csv.writer(o, delimiter="\t")
    w.writerow(["locus", "name", "contig", "genes_on_contig", "gene_idx", "offset", "start", "end", "strand", "aa", "best_ko", "ko_score", "ko_threshold", "ko_evalue", "ko_passes", "ko_definition", "hyddb_group"])
    w.writerows(rows)
