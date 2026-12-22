import os
O = (os.environ.get("LEHEN_ROOT", ".") + "/3_AZA_Final/20_virome/coverm")

names, seqs, order = [], {}, []
cur = None
with open(O + "/pooled.fna") as f:
    for line in f:
        if line.startswith(">"):
            cur = line[1:].strip().split()[0]
            seqs[cur] = []
            order.append(cur)
        else:
            seqs[cur].append(line.strip())
seqs = {k: "".join(v) for k, v in seqs.items()}
length = {k: len(v) for k, v in seqs.items()}
print(f"contigs parsed: {len(seqs)}")

def merged(iv):
    iv = sorted((min(a, b), max(a, b)) for a, b in iv)
    tot, cs, ce = 0, None, None
    for s, e in iv:
        if cs is None:
            cs, ce = s, e
        elif s <= ce + 1:
            ce = max(ce, e)
        else:
            tot += ce - cs + 1; cs, ce = s, e
    if cs is not None:
        tot += ce - cs + 1
    return tot

from collections import defaultdict
hsp = defaultdict(list)
with open(O + "/blast.tsv") as f:
    for line in f:
        q, s, pid, aln, ql, sl, qs, qe, ss, se = line.split("\t")
        if q == s:
            continue
        hsp[(q, s)].append((float(pid), int(aln), int(qs), int(qe), int(ss), int(se)))

E = {}
for (q, s), hs in hsp.items():
    tot = sum(h[1] for h in hs)
    ani = sum(h[0] * h[1] for h in hs) / tot if tot else 0
    qcov = merged([(h[2], h[3]) for h in hs]) / length[q]
    scov = merged([(h[4], h[5]) for h in hs]) / length[s]
    E[(q, s)] = (ani, qcov, scov)

order_by_len = sorted(seqs, key=lambda n: -length[n])
assigned = {}
reps = []
members = defaultdict(list)
for name in order_by_len:
    if name in assigned:
        continue
    assigned[name] = name; reps.append(name); members[name].append(name)
    for o in order_by_len:
        if o in assigned:
            continue
        rec = E.get((name, o))
        cov_short = rec[2] if rec else None
        ani = rec[0] if rec else None
        if rec is None:
            rec2 = E.get((o, name))
            if rec2:
                ani, cov_short = rec2[0], rec2[1]
        if ani is not None and ani >= 95.0 and cov_short is not None and cov_short >= 0.85:
            assigned[o] = name; members[name].append(o)

with open(O + "/votus.fna", "w") as out:
    for r in reps:
        out.write(f">{r}\n")
        s = seqs[r]
        for i in range(0, len(s), 70):
            out.write(s[i:i + 70] + "\n")

with open(O + "/votu_members.tsv", "w") as out:
    out.write("votu_rep\trep_len\tn_members\tmembers\n")
    for r in reps:
        out.write(f"{r}\t{length[r]}\t{len(members[r])}\t{','.join(members[r])}\n")

print(f"vOTUs (representatives): {len(reps)}")
print(f"collapsed from {len(seqs)} contigs  ({len(seqs)-len(reps)} redundant)")
shared = sum(1 for r in reps if len({m.split('__')[0] for m in members[r]}) > 1)
print(f"vOTUs spanning >1 timepoint assembly: {shared}")
