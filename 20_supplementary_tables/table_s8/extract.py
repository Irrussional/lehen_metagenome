"""Table S9, step 1: extract the pta-ackA contig NODE_1726 of the M. mazei MAG, the rest of that MAG, the excluded bin
0012A__spades_maxbin2__bin.013 and the unbinned NODE_186 of the T3 assembly into the work folder.
  GENOMES  folder of the 49 final MAG FASTA files;  S8_WORK  work folder (also read by align.sh and evidence.py)"""
import os, pathlib, re
P = pathlib.Path(os.environ.get("LEHEN_ROOT", ".")) / "3_AZA_Final"
W = pathlib.Path(os.environ.get("S8_WORK", "s8_work")); W.mkdir(parents=True, exist_ok=True)
G = pathlib.Path(os.environ.get("GENOMES", P / "01_ensemble_binning/_curation_clean49f_2026-12-08/genomes_clean49g"))
MM = G / "0012A__spades_metabat2__bin.25.fa"
B13 = P / "01_ensemble_binning/binning_0012A_spades/maxbin2_bins/bin.013.fasta"
A26 = P / "01_ensemble_binning/binning_0026A_spades/contigs_1kb.fa"

def read(fp):
    seqs, h = {}, None
    for line in open(fp):
        if line.startswith(">"): h = line[1:].split()[0]; seqs[h] = []
        else: seqs[h].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}

def write(fp, d):
    with open(fp, "w") as fh:
        for k, v in d.items(): fh.write(f">{k}\n" + "\n".join(v[i:i + 80] for i in range(0, len(v), 80)) + "\n")

mm = read(MM)
node = {k: v for k, v in mm.items() if re.search(r"NODE_1726_length_10226_", k)}
assert len(node) == 1, list(node)
write(W / "NODE_1726.fa", node)
write(W / "mazei_rest.fa", {k: v for k, v in mm.items() if k not in node})
write(W / "bin013.fa", read(B13))
a26 = read(A26)
n186 = {k: v for k, v in a26.items() if re.match(r"NODE_186_length_", k)}
write(W / "0026A_NODE_186.fa", n186)
print("NODE_1726:", list(node), len(next(iter(node.values()))))
print("0026A NODE_186:", [(k, len(v)) for k, v in n186.items()])
print("M. mazei contigs:", len(mm), "bin.013 contigs:", len(read(B13)))
