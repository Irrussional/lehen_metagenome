"""Residues of the Synergistota group 3d and 4d large subunits at the four cysteines that bind the Ni-Fe centre.

Each protein is aligned to a characterised reference (3d: HoxH of Ralstonia eutropha, WP_011154013.1; 4d: Mbh large
subunit of Pyrococcus furiosus, WP_011012581.1), and the residues at the L1 (RxCGxC) and L2 (DPCxxC) motifs are read.
Biopython PairwiseAligner: BLOSUM62, local, gap open -10, gap extend -0.5.
Output: data/motif_windows.tsv, one row per protein and motif
"""
import csv, os, re
from Bio import Align
from Bio.Align import substitution_matrices
REF = {"3d": "WP_011154013.1", "4d": "WP_011012581.1"}
def read_fa(p, key=lambda h: h.split()[0]):
    s, cur = {}, None
    for l in open(p):
        if l[0] == ">": cur = key(l[1:]); s[cur] = []
        else: s[cur].append(l.strip())
    return {k: "".join(v).rstrip("*") for k, v in s.items()}
refs = read_fa(os.environ["HYDDB_FAA"], key=lambda h: h.split("|")[0])
prot = read_fa("work/proteins_49.faa")
names = dict(l.rstrip("\n").split("\t") for l in open("data/mags_49.tsv"))
calls = [r for r in csv.DictReader(open("data/hyddb_calls_49.tsv"), delimiter="\t")
         if r["hyddb_group"] in ("[NiFe] Group 3d", "[NiFe] Group 4d")]
al = Align.PairwiseAligner(mode="local", substitution_matrix=substitution_matrices.load("BLOSUM62"),
                           open_gap_score=-10, extend_gap_score=-0.5)
out = []
for g, rid in REF.items():
    r = refs[rid]
    l1 = re.search(r"R.CG.C", r[:200]); l2 = re.search(r"DPC..C", r[-150:])
    lig = {"L1": (l1.start() + 2, l1.start() + 5), "L2": (len(r) - 150 + l2.start() + 2, len(r) - 150 + l2.start() + 5)}
    print(g, rid, len(r), "L1", r[l1.start():l1.start() + 6], "@", l1.start() + 1, "L2", r[len(r)-150+l2.start():len(r)-150+l2.start()+6], "@", len(r)-150+l2.start()+1)
    out.append([g, "reference", rid, len(r), "L1", r[lig["L1"][0]-4:lig["L1"][1]+5], lig["L1"][0]+1, lig["L1"][1]+1, "C", "C", "", ""])
    out.append([g, "reference", rid, len(r), "L2", r[lig["L2"][0]-4:lig["L2"][1]+5], lig["L2"][0]+1, lig["L2"][1]+1, "C", "C", "", ""])
    for c in [c for c in calls if c["hyddb_group"].endswith(g)]:
        q = prot[c["mag_id"] + "|" + c["orf"]]
        a = al.align(r, q)[0]
        # position in the reference -> position in the protein
        m = {}
        for (rs, re_), (qs, qe) in zip(*a.aligned):
            for k in range(re_ - rs): m[rs + k] = qs + k
        ident = sum(r[i] == q[j] for i, j in m.items()) / len(m)
        for mot, (i1, i2) in lig.items():
            j1, j2 = m.get(i1), m.get(i2)
            win = q[j1-4:j2+5] if j1 is not None and j2 is not None else "(not aligned)"
            out.append([g, names[c["mag_id"]], c["orf"], len(q), mot, win,
                        "" if j1 is None else j1 + 1, "" if j2 is None else j2 + 1,
                        "" if j1 is None else q[j1], "" if j2 is None else q[j2], f"{100*ident:.1f}", len(m)])
with open("data/motif_windows.tsv", "w", newline="") as o:
    w = csv.writer(o, delimiter="\t")
    w.writerow(["group", "name", "orf_or_ref", "aa", "motif", "window_-4_+5", "pos_cys1", "pos_cys2", "res1", "res2", "pident_to_ref_aligned", "aligned_cols"])
    w.writerows(out)
for r in out: print("\t".join(map(str, r)))
