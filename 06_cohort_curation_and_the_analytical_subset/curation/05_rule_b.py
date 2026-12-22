"""Rule (b) decision. A contig carrying a 16S or 23S rRNA gene (barrnap) is removed when
 (i) its 16S rRNA gene is classified (SILVA 138.2, DADA2 minBoot 80) to an order other than the GTDB order of its MAG, or
 (ii) the GC content of its sequence outside the rRNA genes (at least 500 bp) is outside the 2.5th-97.5th percentile
      of the GC content of the contigs of its MAG.
Order, because SILVA and GTDB family names differ within orders (e.g. Synergistaceae against Thermosynergistaceae).
Run from the curation working folder; writes rrna/rule_b_decisions.tsv."""
import csv, collections, os, statistics
import numpy as np
O = os.getcwd()
META = os.environ.get("LEHEN_ROOT", ".") + "/3_AZA_Final/01_ensemble_binning/_augmented_catalog/multibin_v5/INTEGRATED_METADATA_v5.tsv"
def read(p):
    d, k = {}, None
    for l in open(p):
        if l.startswith(">"): k = l[1:].split()[0]; d[k] = []
        else: d[k].append(l.strip())
    return {k: "".join(v).upper() for k, v in d.items()}
gc = lambda s: (s.count("G") + s.count("C")) / max(1, sum(s.count(c) for c in "ACGT"))
recs = read(f"{O}/union_ref/union_ref.fa")
cand = {r["ref_name"]: r["best_mag"] for r in csv.DictReader(open(f"{O}/union_ref/accepted.tsv"), delimiter="\t")}
mag_of = {k: (cand[k] if k.startswith("cand|") else k.split("|")[0]) for k in recs}
gcs = collections.defaultdict(list)
for k, s in recs.items(): gcs[mag_of[k]].append(gc(s))
pct = {m: np.percentile(v, [2.5, 97.5]) for m, v in gcs.items()}
order = {}
for r in csv.DictReader(open(META), delimiter="\t"):
    o = [x[3:] for x in r["gtdbtk_classification"].split(";") if x.startswith("o__")]
    order[r["bin"]] = o[0] if o else ""
silva = collections.defaultdict(list)
for r in csv.DictReader(open(f"{O}/rrna/16S_silva.tsv"), delimiter="\t"):
    silva[r["gene"].split("#")[0]].append(r["Order"])
out = []
for r in csv.DictReader(open(f"{O}/rrna/rrna_contigs.tsv"), delimiter="\t"):
    if "16S" not in r["rrna_genes"] and "23S" not in r["rrna_genes"]:
        continue
    m = r["mag"]; lo, hi = pct[m]
    so = [x for x in silva.get(r["contig"], []) if x not in ("NA", "Incertae Sedis")]
    order_mismatch = any(x != order[m] for x in so)
    g = float(r["gc_non_rrna"]) if r["gc_non_rrna"] else None
    gc_out = g is not None and not (lo <= g <= hi)
    out.append(dict(contig=r["contig"], mag=m, length=r["length"], rrna_genes=r["rrna_genes"], gtdb_order=order[m],
                    silva_order=";".join(silva.get(r["contig"], [])), gc_non_rrna=r["gc_non_rrna"],
                    mag_gc_p2_5=round(lo, 4), mag_gc_p97_5=round(hi, 4), order_mismatch=order_mismatch, gc_outside=gc_out,
                    remove=order_mismatch or gc_out))
with open(f"{O}/rrna/rule_b_decisions.tsv", "w", newline="\n") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(out)
for r in out:
    print(r["mag"][:31], r["contig"].split("|")[-1][:26], r["length"], r["rrna_genes"][:22], r["gtdb_order"][:16], r["silva_order"][:22], r["gc_non_rrna"], r["mag_gc_p2_5"], r["mag_gc_p97_5"], "REMOVE" if r["remove"] else "", sep="\t")
