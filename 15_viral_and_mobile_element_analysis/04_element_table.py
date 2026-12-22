# -*- coding: utf-8 -*-
"""Read share of every vOTU that holds more than 2 % of the viral reads at any timepoint, with its class, host and the
evidence of the host assignment (provirus in a host contig, CRISPR spacer or co-binning; Supplementary Methods 8).
Input: the vOTU CoverM matrix of 03_map_votus.sh (VOTU_MATRIX). Output: element_table.tsv in VIROME_SWEEP."""
import csv, os
ROOT = os.environ.get("LEHEN_ROOT", ".")
VIR = os.path.join(ROOT, "3_AZA_Final", "20_virome", "coverm")
TP = ["T1","T2","T3","T4"]; LIB = {"T1":"0003A","T2":"0012A","T3":"0026A","T4":"0031A"}  # T1 reads = 0003A
EL = [  # key, label, class, host , evidence
 ("T1c__NODE_553", "baseline phage, 38.2 kb",           "baseline cohort (collapses with T1 dominants)", "M. formicicum (concoct__65)", "co-binned member; no spacer (257 formicicum spacers screened)"),
 ("T1c__NODE_416", "T1 phage, 46.6 kb DTR (complete)",  "baseline cohort", "undetermined", "full-length copy in concoct__17 (Clostridia) and concoct__16 (JANQEZ01); no spacer"),
 ("T1c__NODE_182", "T1 provirus, 56.7 kb (P2-like)",    "baseline cohort", "bin.006 organism (0039A spades maxbin2 bin.006, unclassified bacterium)", "provirus in a 74 kb bin.006 contig; no spacer"),
 ("T1c__NODE_658", "T1 phage, 32.9 kb",                 "baseline cohort", "bin.006 organism", "binned member of bin.006; 1 near spacer (concoct__13, 29/35)"),
 ("T1c__NODE_2",   "T1 provirus, 42.4 kb in 372 kb contig", "baseline cohort", "bin.008 organism (0039A megahit maxbin2 bin.008, unclassified)", "329 kb host flank is the bin.008 contig; not formicicum (cov 297 vs 3800)"),
 ("T3__NODE_126",  "Methanobacterium-lineage phage A (34 kb)", "persistent Methanobacterium-associated", "concoct__9 lineage (Methanobacterium shrapnel: 126 kb >=97 % to formicicum, repeat 29/30)", "32 kb co-binned in concoct__9; same phage as NODE_483 (97.8-100 % over 17 kb)"),
 ("T2__NODE_483",  "Methanobacterium-lineage phage A (27.7 kb, T2 assembly)", "persistent Methanobacterium-associated", "concoct__9 lineage", "binned member of concoct__9"),
 ("T1c__NODE_407", "T1 provirus induced at T2, 42.6 kb (Mu-like)", "T2 induction", "M. formicicum", "CRISPR: concoct__65 spacer 35/35 + 2 x 29/35; flank unbinned"),
 ("T2__NODE_597",  "Proteiniphilum provirus, 20.7 kb",  "T2 induction (resident prophage)", "Proteiniphilum sp011620695 (0026A megahit maxbin2 bin.006, 97.5 %)", "provirus in a bin.006 contig, full length"),
 ("T4__NODE_90",   "T2 spike phage, 45.0 kb",           "T2 spike", "concoct__9 lineage (Methanobacterium)", "CRISPR: 8 concoct__9 spacers (4 exact 36-38 bp) + 1 concoct__17; no co-binning"),
 ("T3__NODE_63",   "UBA1876 provirus, 35.5 kb",         "resident prophage tracking its host", "UBA1876 sp003446665 (0012A spades metabat2 bin.19, 99 %)", "31 kb in bin.19; integrase; reads track host RA"),
 ("T4__NODE_100",  "persistent phage, 43.1 kb (lambda/P2-like)", "persistent T2-T4", "Methanobacteriaceae concoct__13 by CRISPR (30 spacers, 17 exact); 9 spacers from concoct__37/bin.003/bin.004/concoct__12", "2.5 kb co-binned in bin.004/concoct__12; concoct__13 shares 65 kb >=95 % with formicicum"),
 ("T2__NODE_115",  "Mu-like provirus, 40.9 kb",         "persistent T3-T4 (T3-phage host lineage)", "Moorella sp003116935 (bin.017, 99.9 %) provirus context; 34 kb / 26 kb also in concoct__12 / bin.003", "provirus in a 63.6 kb Moorella contig; near spacers Proteiniphilum bin.013 (35/36)"),
 ("T3__NODE_399",  "host-lineage fragment, 13.8 kb",    "persistent T3-T4 (T3-phage host lineage)", "concoct__12 lineage", "14 kb co-binned in concoct__12"),
 ("T4__NODE_441",  "host-lineage fragment, 15.6 kb",    "T4 (T3-phage host lineage)", "bin.003 lineage", "binned member of bin.003"),
 ("T4__NODE_108",  "T4 phage, 41.5 kb (Mu/P2-like tail, XhlA)", "T4 newcomer", "undetermined", "no spacer, no cohort homology"),
 ("T4__NODE_117",  "T4 phage, 40.0 kb DTR (complete; temperate genes)", "T4 newcomer", "Syntrophaceticus (0026A spades concoct__41, 31.6 %) by co-binning", "23.5 kb in 10 hits in concoct__41; no spacer"),
 ("T4__NODE_87",   "T4 phage, 45.5 kb DTR (complete)",  "T4 newcomer", "undetermined", "no spacer, no cohort homology"),
 ("T3__NODE_171",  "T3 phage seg 1", "T3 phage (named)", "concoct__37/concoct__12/bin.003 lineage", "prior record"),
 ("T4__NODE_146",  "T3 phage seg 2", "T3 phage (named)", "same", "prior record"),
 ("T2__NODE_783",  "T2 phage", "T2 phage (named)", "same lineage", "prior record"),
 ("T3__NODE_268",  "T2 phage", "T2 phage (named)", "same lineage", "prior record"),
 ("T2__NODE_3791", "T2 phage lysis module", "T2 phage (named)", "same lineage", "prior record"),
 ("T2__NODE_4072", "T2 fragment", "T2 fragments (named)", "same lineage", "prior record"),
 ("T4__NODE_1034", "T2 fragment", "T2 fragments (named)", "same lineage", "prior record"),
 ("T3__NODE_2601", "T2 fragment", "T2 fragments (named)", "same lineage", "prior record"),
 ("T2__NODE_3459", "5 kb DTR element", "5 kb DTR (named)", "none", "prior record"),
]
total = {l: int(n) for l, n in csv.reader(open(os.path.join(VIR, "total_reads.tsv")), delimiter="\t")}
rows = {}
with open(os.path.join(VIR, os.environ.get("VOTU_MATRIX", "coverm_contig_matrix_id95_T1-0003A.tsv")), encoding="utf-8") as f:
    rd = csv.reader(f, delimiter="\t"); hdr = next(rd)
    rc = {t: [i for i, h in enumerate(hdr) if LIB[t] in h and h.endswith("Read Count")][0] for t in TP}
    allrows = list(rd)
viral = {t: sum(int(r[rc[t]]) for r in allrows) for t in TP}
for r in allrows: rows[r[0].split("_length_")[0]] = [int(r[rc[t]]) for t in TP]
SW = os.environ.get("VIROME_SWEEP", os.path.join(ROOT, "3_AZA_Final", "09_virome", "sweep"))
with open(os.path.join(SW, "element_table.tsv"), "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["votu", "label", "class", "host", "evidence", "reads_T1", "reads_T2", "reads_T3", "reads_T4", "pctviral_T1", "pctviral_T2", "pctviral_T3", "pctviral_T4", "pctall_T1", "pctall_T2", "pctall_T3", "pctall_T4"])
    print("%-16s %-52s %s" % ("votu", "class", "% of viral reads T1/T2/T3/T4"))
    for k, lab, cls, host, ev in EL:
        v = rows[k]
        pv = [100.0*v[i]/viral[t] for i, t in enumerate(TP)]; pa = [100.0*v[i]/total[LIB[t]] for i, t in enumerate(TP)]
        w.writerow([k, lab, cls, host, ev] + v + [round(x, 2) for x in pv] + [round(x, 4) for x in pa])
        print("%-16s %-52s %5.1f %5.1f %5.1f %5.1f" % (k, cls[:52], *pv))
# class sums
import collections
cs = collections.OrderedDict()
for k, lab, cls, host, ev in EL:
    c = cls.split(" (")[0] if "named" not in cls else "named five groups"
    cs.setdefault(c, [0,0,0,0])
    for i in range(4): cs[c][i] += rows[k][i]
named = sum(cs[c][i] for c in cs if c=="named five groups" for i in range(4))
print("\nclass sums (% of viral reads):")
for c, v in cs.items(): print("   %-48s %5.1f %5.1f %5.1f %5.1f" % (c, *[100.0*v[i]/viral[t] for i,t in enumerate(TP)]))
acc = [sum(v[i] for v in cs.values()) for i in range(4)]
print("   %-48s %5.1f %5.1f %5.1f %5.1f" % ("all 27 elements together", *[100.0*acc[i]/viral[t] for i,t in enumerate(TP)]))
print("   %-48s %5.1f %5.1f %5.1f %5.1f" % ("remaining 875 vOTUs", *[100.0-100.0*acc[i]/viral[t] for i,t in enumerate(TP)]))
