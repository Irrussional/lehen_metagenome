"""Union reference for per-contig coverage (input to rule (a); no abundance is computed from it):
every contig of the 49 cleaned MAGs (build_genome_set_49.py) except the contigs suffixed _added, the two
Thermacetogenium CODH/ACS contigs of its sister bin 0031A__megahit_concoct__17, and the unbinned contigs accepted
by the contig assignment (../contig_assignment). Names: <MAG>|<contig> for MAG contigs, cand|<asm>|<contig> for
the accepted candidates. Competitive mapping depends only on the reference sequences, so per-contig coverage from
this union serves the final MAG membership.
Run from the curation working folder; writes union_ref/union_ref.fa and union_ref/accepted.tsv."""
import csv, os
ROOT = os.environ.get("LEHEN_ROOT", ".")
B = f"{ROOT}/3_AZA_Final/01_ensemble_binning"
D = os.environ.get("CLEANED", f"{B}/_augmented_catalog/_clean49_remap/genomes_clean49d")
R = os.environ.get("ASSIGN_DIR", f"{B}/_refined_clean49_2026-12-03")
SISTER = f"{B}/binning_0031A_megahit/concoct_bins/17.fa"
OUT = "union_ref"
os.makedirs(OUT, exist_ok=True)
def read(p):
    d, k = {}, None
    for l in open(p):
        if l.startswith(">"): k = l[1:].split()[0]; d[k] = []
        else: d[k].append(l.strip())
    return {k: "".join(v) for k, v in d.items()}
recs, dropped = {}, 0
for f in sorted(os.listdir(D)):
    m = f[:-3]
    for c, s in read(f"{D}/{f}").items():
        if c.endswith("_added"): dropped += 1; continue
        recs[f"{m}|{c}"] = s
assert dropped == 21, dropped
th = "0031A__megahit_metabat2__bin.1"
sister = read(SISTER)
for c in ("k141_15370", "k141_3434"):
    recs[f"{th}|{c}"] = sister[c]
cand = read(f"{R}/candidates.fna")
acc = [r for r in csv.DictReader(open(f"{R}/candidates_judged.tsv"), delimiter="\t") if r["verdict"] == "accept"]
with open(f"{OUT}/accepted.tsv", "w", newline="\n") as o:
    o.write("ref_name\tbest_mag\tlength\n")
    for r in acc:
        n = f"cand|{r['assembly']}|{r['contig']}"; recs[n] = cand[f"{r['assembly']}|{r['contig']}"]
        o.write(f"{n}\t{r['best_mag']}\t{r['length']}\n")
with open(f"{OUT}/union_ref.fa", "w", newline="\n") as o:
    for k, s in recs.items(): o.write(f">{k}\n{s}\n")
print(len(recs), "contigs;", len(acc), "accepted candidates;", sum(map(len, recs.values())), "bp")
