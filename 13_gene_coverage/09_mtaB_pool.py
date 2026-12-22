# mtaB pool of the community on the four-assembly gene catalogue (the catalogue of the Methods, "Gene coverage"):
# which carrier each mtaB-bearing representative belongs to, and each carrier's share of the mtaB read coverage at
# T1 to T4 (T1 reads = 0003A).
# Screen: every 95 % cluster representative that (a) carries K04480 in its own KofamScan assignment, or (b) is hit by
# the custom mtaB profile (11_custom_hmm_searches_for_methanol_handling_genes/hmm/mtaB.hmm; MTAB_HMM overrides) at
# E <= 1e-10, the cut-off of the MAG panel (parse_v5_hmm_hits.py). Inputs and outputs in the catalogue folder (CATALOGUE).
# Carrier: highest protein identity (global alignment, identities / shorter length) to the mtaB of a MAG in
# 03_annotation/v5/mtaB_inspection/mtaB_11hit_evidence.tsv; assigned at >= 95 %, otherwise "unassigned".
# CURATED (contig -> carrier) would assign a representative to a MAG whatever its best identity; it is empty for the
# paper, so every representative is assigned by identity alone.
# CoPM: mean depth of the representative / summed mean depth of all representatives x 1e6.
# Usage: python 09_mtaB_pool.py
import collections, os, subprocess
import pandas as pd
from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get("LEHEN_ROOT", ".")
CAT = os.environ.get("CATALOGUE", os.path.join(os.environ.get("LEHEN_ROOT", "."), "3_AZA_Final", "07_gene_centric_diffabund", "catalogue_4asm"))
HMM = os.environ.get("MTAB_HMM", os.path.join(os.path.dirname(HERE), "11_custom_hmm_searches_for_methanol_handling_genes",
                                               "hmm", "mtaB.hmm"))
EVID = os.path.join(ROOT, "3_AZA_Final", "03_annotation", "v5", "mtaB_inspection", "mtaB_11hit_evidence.tsv")
PMP = os.path.join(ROOT, "3_AZA_Final", "03_annotation", "v5", "per_mag_proteins")
COV = os.path.join(CAT, "gene_coverage_4asm_id95_T1-0003A.tsv")
SAMPLES = {"0003A": "T1", "0012A": "T2", "0026A": "T3", "0031A": "T4"}
TPS = ["T1", "T2", "T3", "T4"]
EVALUE_CUTOFF = 1e-10
CURATED = {}   # contig -> carrier; empty: contigs assigned by evidence are not counted for a MAG
OUT = os.path.join(os.environ.get("GENECOV_OUT", CAT), "mtaB_pool_4asm_id95_T1-0003A")
os.makedirs(OUT, exist_ok=True)


# representatives and their proteins
reps = set()
for l in open(os.path.join(CAT, "genes95_cluster.tsv")):
    reps.add(l.split("\t")[0])
prot = {}
for rec in SeqIO.parse(os.path.join(CAT, "proteins.faa"), "fasta"):
    if rec.id in reps:
        prot[rec.id] = str(rec.seq).rstrip("*")
assert len(prot) == len(reps), (len(prot), len(reps))
rep_faa = os.path.join(OUT, "representatives.faa")
if not os.path.exists(rep_faa):
    with open(rep_faa, "w") as fh:
        for k, s in prot.items():
            fh.write(f">{k}\n{s}\n")

# (a) K04480 by KofamScan
ko = set()
for l in open(os.path.join(CAT, "kofam_assigned.tsv")):
    g, k = l.split("\t")[:2]
    if k.strip() == "K04480" and g in reps:
        ko.add(g)

# (b) custom mtaB_bac profile
tbl = os.path.join(OUT, "mtaB_bac_vs_representatives.tbl")
subprocess.run(["hmmsearch", "--cpu", "8", "--noali", "--tblout", tbl, "-o", os.devnull, HMM, rep_faa], check=True)
hmm = {}
for l in open(tbl):
    if l.startswith("#"):
        continue
    f = l.split()
    if float(f[4]) <= EVALUE_CUTOFF:
        hmm[f[0]] = (float(f[4]), float(f[5]))

# carrier reference proteins
ev = pd.read_csv(EVID, sep="\t")
ref = {}
for _, r in ev.iterrows():
    for rec in SeqIO.parse(os.path.join(PMP, f"{r.bin}.faa"), "fasta"):
        if rec.id == r.protein_id:
            ref[(r.taxonomy, r.protein_id)] = str(rec.seq).rstrip("*")
assert len(ref) == len(ev), "missing carrier reference protein"

al = PairwiseAligner(mode="global", substitution_matrix=substitution_matrices.load("BLOSUM62"),
                     open_gap_score=-10, extend_gap_score=-0.5)


def identity(a, b):
    aln = al.align(a, b)[0]
    same = sum(1 for (s1, e1), (s2, _) in zip(*aln.aligned) for i in range(e1 - s1) if a[s1 + i] == b[s2 + i])
    return same / min(len(a), len(b))


cov = pd.read_csv(COV, sep="\t")
cov = cov.rename(columns={cov.columns[0]: "rep"}).set_index("rep")
mean = pd.DataFrame(index=cov.index)
for s, t in SAMPLES.items():
    col = [c for c in cov.columns if s in c and c.endswith(" Mean")]
    assert len(col) == 1, (s, col)
    mean[t] = cov[col[0]].astype(float)
copm = mean / mean.sum() * 1e6

rows = []
for g in sorted(ko | set(hmm)):
    best_id, best = max((identity(prot[g], s), k) for k, s in ref.items())
    rows.append(dict(rep=g, aa=len(prot[g]), K04480=g in ko,
                     hmm_evalue=hmm.get(g, (None, None))[0], hmm_score=hmm.get(g, (None, None))[1],
                     best_ref=f"{best[0]} | {best[1]}", identity=round(100 * best_id, 1),
                     carrier=next((c for k, c in CURATED.items() if g.startswith(k + "_")),
                                  best[0] if best_id >= 0.95 else "unassigned"),
                     **{f"CoPM_{t}": copm.loc[g, t] for t in TPS}))
genes = pd.DataFrame(rows)
genes.to_csv(os.path.join(OUT, "mtaB_representatives.tsv"), sep="\t", index=False)

by = genes.groupby("carrier")[[f"CoPM_{t}" for t in TPS]].sum()
by.columns = TPS
share = by / by.sum() * 100
summary = pd.concat({"CoPM": by, "share_pct": share}, axis=1)
summary.loc["ALL"] = list(by.sum()) + [100.0] * 4
summary.to_csv(os.path.join(OUT, "mtaB_pool_by_carrier.tsv"), sep="\t")

pd.set_option("display.width", 250)
print(f"representatives: {len(reps)}; K04480: {len(ko)}; mtaB_bac at E<={EVALUE_CUTOFF:g}: {len(hmm)}; "
      f"union: {len(genes)}")
print(genes.drop(columns=["best_ref"]).round(2).to_string(index=False))
print()
print(summary.round(1).to_string())
