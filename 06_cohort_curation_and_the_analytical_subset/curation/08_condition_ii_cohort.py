"""Final step of the curation: condition ii of the contig assignment counts alignments only to the 49 MAGs and their
dereplicated sister bins, not to bins outside the cohort. A candidate rejected for relatedness alone, from the
assembly of its MAG, whose related bins all lie outside the 49 is added to its MAG. This admits one contig, NODE_1726
of the T2 metaSPAdes assembly, to Methanosarcina mazei (asserted); rules (a) to (d) do not touch it.
Run from the curation working folder after 07_build_curated_set.py; writes genomes_49/, genomes_49.md5 and appends
to CURATION_LOG.tsv."""
import csv, glob, hashlib, os, shutil, collections
O = os.getcwd()
REF = os.environ.get("ASSIGN_DIR", os.environ.get("LEHEN_ROOT", ".") + "/3_AZA_Final/01_ensemble_binning/_refined_clean49_2026-12-03")
c49 = {os.path.basename(f)[:-3] for f in glob.glob(f"{O}/genomes_curated/*.fa")}
rel = collections.defaultdict(set)
for l in open(f"{REF}/candidates_vs_mags_asm20.paf"):
    f = l.split("\t"); rel[f[0]].add(f[5].split("|")[0])
rows = list(csv.reader(open(f"{REF}/candidates_judged.tsv"), delimiter="\t")); h = rows[0]
ix = {k: h.index(k) for k in ("same_assembly", "verdict", "best_mag")}
add = []
for r in rows[1:]:
    if r[ix["verdict"]] != "reject:related_genome" or r[ix["same_assembly"]] != "True":
        continue
    key = f"{r[0]}|{r[1]}"
    if rel[key] and not (rel[key] & c49):
        add.append((r[0], r[1], int(r[2]), r[ix["best_mag"]], sorted(rel[key])))
assert [(a[0], a[1].split("_length")[0], a[3]) for a in add] == [("0012A", "NODE_1726", "0012A__spades_metabat2__bin.25")], add
seqs, cur = {}, None
for l in open(f"{REF}/candidates.fna"):
    if l.startswith(">"): cur = l[1:].strip(); seqs[cur] = []
    else: seqs[cur].append(l.strip())
G = f"{O}/genomes_49"
shutil.copytree(f"{O}/genomes_curated", G)
for asm, contig, L, mag, related in add:
    with open(f"{G}/{mag}.fa", "a", newline="\n") as fo:
        fo.write(f">{contig}\n" + "".join(seqs[f"{asm}|{contig}"]) + "\n")
    with open(f"{O}/CURATION_LOG.tsv", "a", newline="\n") as fo:
        fo.write(f"{mag}\tadd\t{contig}\t{L}\t1\tcondition ii: related only to bins outside the 49 ({', '.join(related)})\n")
with open(f"{O}/genomes_49.md5", "w", newline="\n") as o:
    for f in sorted(os.listdir(G)):
        o.write(f"{hashlib.md5(open(f'{G}/{f}', 'rb').read()).hexdigest()}  {f}\n")
print("added", [(a[0], a[1], a[3]) for a in add])
