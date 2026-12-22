"""Gene coordinates for the figure: each Synergistota [NiFe] 4d and 3d locus, oriented so the large subunit
points right, clipped to the span of hydrogenase-module and antiporter genes plus one flanking gene,
with contig ends marked. Input: data/loci_3d_4d_synergistota.tsv. Output: data/fig_loci.tsv, data/fig_contig_ends.tsv."""
import csv
CAT = {
 "4d": {"K18016": "large", "K18017": "hmod", "K18023": "hmod", "K12138": "hmod", "K15831": "hmod", "K00338": "hmod", "K14091": "hmod",
        "K05568": "mrp", "K05567": "mrp", "K07242": "mrp", "K05571": "mrp", "K05570": "mrp", "K14117": "mrp", "K14118": "mrp", "K14113": "mrp", "K14114": "mrp", "K05565": "mrp", "K05566": "mrp", "K05569": "mrp"},
 "3d": {"K00436": "large", "K18007": "small", "K03605": "prot",
        "K05299": "fdh", "K00336": "fdh", "K22339": "fdh", "K17992": "fdh", "K22340": "fdh", "K18331": "fdh", "K17999": "fdh"}}
rows = list(csv.DictReader(open("data/loci_3d_4d_synergistota.tsv"), delimiter="\t"))
loci = {}
for r in rows:
    loci.setdefault((r["locus"], r["name"], r["contig"], int(r["gene_idx"]) - int(r["offset"])), []).append(r)
out, ends = [], []
for (g, name, contig, fidx), gl in loci.items():
    focal = [r for r in gl if r["offset"] == "0"][0]
    fwd = focal["strand"] == "1"
    for r in gl: r["cat"] = CAT[g].get(r["best_ko"], "other") if r["ko_score"] else "other"
    lim = 8 if g == "3d" else 12   # cluster genes counted only this close to the large subunit
    keep = sorted(int(r["offset"]) for r in gl if r["cat"] != "other" and abs(int(r["offset"])) <= lim)
    lo, hi = keep[0] - 1, keep[-1] + 1
    sel = [r for r in gl if lo <= int(r["offset"]) <= hi]
    s0 = min(int(r["start"]) for r in sel); e0 = max(int(r["end"]) for r in sel)
    n = int(focal["genes_on_contig"]); idxs = [int(r["gene_idx"]) for r in sel]
    copy = "" if not (name.startswith("Thermosynergistes") and g == "3d") else ("1" if focal["gene_idx"] == "84" else "2")
    for r in sel:
        s, e = int(r["start"]), int(r["end"])
        x, xe = (s - s0, e - s0) if fwd else (e0 - e, e0 - s)
        out.append([g, name, copy, contig, r["gene_idx"], r["offset"], x, xe, (r["strand"] == "1") == fwd, r["cat"], r["best_ko"], r["aa"]])
    # contig ends falling inside the drawn window: first or last gene of the contig is drawn
    span = e0 - s0
    if 1 in idxs: ends.append([g, name, copy, 0 if fwd else span])
    if n in idxs: ends.append([g, name, copy, span if fwd else 0])
with open("data/fig_loci.tsv", "w", newline="") as o:
    w = csv.writer(o, delimiter="\t"); w.writerow(["locus", "name", "copy", "contig", "gene_idx", "offset", "x", "xend", "forward", "category", "ko", "aa"]); w.writerows(out)
with open("data/fig_contig_ends.tsv", "w", newline="") as o:
    w = csv.writer(o, delimiter="\t"); w.writerow(["locus", "name", "copy", "x"]); w.writerows(ends)
for r in out: print(r[0], r[1][:18], r[2], r[5], r[9], r[10], r[8])
print(ends)
