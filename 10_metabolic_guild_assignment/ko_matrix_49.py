"""KO count matrix of the 49 MAGs from the genes on their curated contigs, the input of metabolic_guild_assignment.py.

Counts the KofamScan hits above the KO's adaptive threshold (rows marked *) in the full KofamScan output of the 76
representatives and in added_contigs_kofam.tsv, keeping only genes whose contig is in the final FASTA file of its MAG.
The 27 representatives outside the 49 keep the counts of the full matrix. Run from the root of the repository.
  KOFAM_FULL   full KofamScan output of the 76 representatives (all hits)
  KOFAM_MATRIX KO count matrix of the 76 representatives, used for its row and column order
  GENOMES      folder of the 49 final MAG FASTA files
Output: 10_metabolic_guild_assignment/out/ko_matrix_49.tsv
"""
import collections
import glob
import os

import pandas as pd

ROOT = os.environ.get("LEHEN_ROOT", ".")
ANN = f"{ROOT}/3_AZA_Final/03_annotation/v5/kofam_full"
FULL = os.environ.get("KOFAM_FULL", f"{ANN}/v5_kofam_full.tsv")
MATRIX = os.environ.get("KOFAM_MATRIX", f"{ANN}/v5_kofam_ko_matrix.tsv")
GENOMES = os.environ.get("GENOMES", f"{ROOT}/3_AZA_Final/01_ensemble_binning/_curation_clean49f_2026-12-08/genomes_clean49g")
ADDED = "10_metabolic_guild_assignment/added_contigs_kofam.tsv"
OUT = "10_metabolic_guild_assignment/out/ko_matrix_49.tsv"

contigs = {}
for f in glob.glob(os.path.join(GENOMES, "*.fa")):
    contigs[os.path.basename(f)[:-3]] = {l[1:].split()[0] for l in open(f) if l.startswith(">")}
assert len(contigs) == 49, len(contigs)

counts = collections.Counter()
for path in (FULL, ADDED):
    for line in open(path, encoding="utf-8", errors="replace"):
        if not line.startswith("*"):
            continue
        f = line.split("\t")
        mag, orf = f[1].split("~", 1)
        if mag in contigs and orf.rsplit("_", 1)[0] in contigs[mag]:
            counts[(mag, f[2])] += 1

full = pd.read_csv(MATRIX, sep="\t", index_col=0)
s = pd.Series(counts)
s.index = pd.MultiIndex.from_tuples(s.index)
m = s.unstack(fill_value=0)
m = m.reindex(columns=full.columns.union(m.columns), fill_value=0)
out = full.reindex(columns=m.columns, fill_value=0)
out.loc[list(contigs)] = m.reindex(index=list(contigs), fill_value=0)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
out.astype(int).to_csv(OUT, sep="\t")
print(f"wrote {OUT}: {out.shape[0]} MAGs x {out.shape[1]} KOs; the 49 from their curated contigs")
