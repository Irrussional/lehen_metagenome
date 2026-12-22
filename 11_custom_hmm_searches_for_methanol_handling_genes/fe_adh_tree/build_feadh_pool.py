#!/usr/bin/env python3
import subprocess
import sys
from pathlib import Path

prot, ids, hmm, out = (Path(a) for a in sys.argv[1:5])
out.mkdir(parents=True, exist_ok=True)
mags = {l.strip() for l in open(ids) if l.strip()}
assert len(mags) == 49, len(mags)

sub = out / "proteins_49.faa"
seqs, name, emit = {}, None, False
with open(sub, "w") as fh:
    for line in open(prot):
        if line.startswith(">"):
            emit = line[1:].split("~")[0] in mags
            name = line[1:].split()[0] if emit else None
            if emit:
                seqs[name] = []
        if emit:
            fh.write(line)
            if not line.startswith(">"):
                seqs[name].append(line.strip())
print(f"proteins of the 49 MAGs: {len(seqs)}")

tbl = out / "PF00465_49.tbl"
subprocess.run(["hmmsearch", "--cut_ga", "--cpu", "4", "--tblout", str(tbl), "-o", str(out / "PF00465_49.log"),
                str(hmm), str(sub)], check=True)
hits = [l.split()[0] for l in open(tbl) if l.strip() and not l.startswith("#")]
carriers = {h.split("~")[0] for h in hits}
print(f"PF00465 hits (--cut_ga): {len(hits)} sequences in {len(carriers)} of 49 MAGs")

with open(out / "FeADH_pool_49.fasta", "w") as fh:
    for h in hits:
        fh.write(f">{h}\n{''.join(seqs[h])}\n")
