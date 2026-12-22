#!/usr/bin/env python3
import re
import sys

from Bio import SeqIO

pool, panel, ctrl, out = sys.argv[1:5]

def sanitise(label: str) -> str:
    return re.sub(r"[\s:;,()\[\]|]+", "_", label).strip("_")

records = {}
for path, tag in ((pool, "cohort"), (panel, "panel"), (ctrl, "negctrl")):
    for rec in SeqIO.parse(path, "fasta"):
        records[sanitise(f"{tag}__{rec.id}")] = str(rec.seq).replace("*", "")
with open(out, "w", newline="\n") as fh:
    for label, seq in records.items():
        fh.write(f">{label}\n{seq}\n")
print(f"wrote {out} ({len(records)} sequences)")
