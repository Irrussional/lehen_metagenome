#!/usr/bin/env python3
import os
import csv
from pathlib import Path
from collections import defaultdict

ANN = Path((os.environ.get("LEHEN_ROOT", ".") + "/3_AZA_Final/03_annotation/v5"))
RAW = ANN / "panel_hits_raw.tbl"
FILT_OUT = ANN / "panel_hits_filtered.tsv"
COUNTS_OUT = ANN / "per_mag_hit_counts.tsv"
MD_OUT = ANN / "per_mag_hit_counts.md"
META = Path((os.environ.get("LEHEN_ROOT", ".") + "/3_AZA_Final/01_ensemble_binning/_augmented_catalog/multibin_v5/INTEGRATED_METADATA_v5.tsv"))

EVALUE_CUTOFF = 1e-10

NAME_TO_LABEL = {
    "mtaB_bac_aligned":     "mtaB_bac",
    "methanol_ADH_aligned": "methanol_ADH",
    "ethanol_ADH_aligned":  "ethanol_ADH",
    "ADH_zinc_N":           "PF00107_ADH_zinc_N",
    "Fe-ADH":               "PF00465_Fe_ADH",
    "mtvB_aligned":         "mtvB",
    "mtoB_aligned":         "mtoB",
}
HMMS = ["mtaB_bac","methanol_ADH","ethanol_ADH","PF00107_ADH_zinc_N",
        "PF00465_Fe_ADH","mtvB","mtoB"]

per_hit = {}
with RAW.open() as fh:
    for line in fh:
        if line.startswith("#") or not line.strip():
            continue
        p = line.split()
        target = p[0]
        query_raw = p[2]
        evalue = float(p[4])
        if evalue > EVALUE_CUTOFF:
            continue
        if query_raw not in NAME_TO_LABEL:
            continue
        query = NAME_TO_LABEL[query_raw]
        if "~" not in target:
            continue
        genome, prot = target.split("~", 1)
        score = float(p[5])
        key = (genome, query, prot)
        if key not in per_hit or evalue < per_hit[key]["evalue"]:
            per_hit[key] = {"evalue": evalue, "score": score}

with FILT_OUT.open("w") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["genome","hmm","protein_id","evalue","score"])
    for (g,h,p), v in sorted(per_hit.items()):
        w.writerow([g,h,p,v["evalue"],v["score"]])
print(f"Wrote {FILT_OUT} - {len(per_hit)} hits at E <= {EVALUE_CUTOFF:.0e}")

counts = defaultdict(lambda: {h:0 for h in HMMS})
for (g,h,p), v in per_hit.items():
    if h in HMMS:
        counts[g][h] += 1

all_bins = []
with META.open() as fh:
    rdr = csv.DictReader(fh, delimiter="\t")
    for r in rdr:
        all_bins.append((r["bin"], r.get("gtdbtk_classification",""), r.get("cohort_role","")))

with COUNTS_OUT.open("w") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["bin","cohort_role","gtdbtk_classification"]+HMMS+["total"])
    for bin_id, classif, role in all_bins:
        c = counts.get(bin_id, {h:0 for h in HMMS})
        total = sum(c.values())
        w.writerow([bin_id, role, classif] + [c[h] for h in HMMS] + [total])
print(f"Wrote {COUNTS_OUT}")

with MD_OUT.open("w") as fh:
    fh.write("# HMM panel hits (E <= 1e-10)\n\n")
    fh.write("Source HMMs: `panel_all.hmm`, the profiles in `hmm/`\n\n")
    fh.write("Profiles: bacterial MtaB, methanol-ADH, ethanol-ADH, PF00107 ADH zinc-N, PF00465 Fe-ADH, MtvB, MtoB\n\n")
    fh.write(f"Total hits: {len(per_hit)} across {len([b for b in all_bins if counts.get(b[0])])} MAGs\n\n")
    fh.write("## MAGs with at least one hit\n\n")
    fh.write("| bin | tier | classification | " + " | ".join(HMMS) + " | total |\n")
    fh.write("|---|---|---|" + "|".join("---" for _ in HMMS) + "|---|\n")
    for bin_id, classif, role in all_bins:
        if bin_id not in counts:
            continue
        c = counts[bin_id]
        species = classif.split(";")[-1].replace("s__","").replace("g__","g_") if classif else ""
        species = species[:60] if species else ""
        fh.write(f"| `{bin_id}` | {role} | {species} | " +
                 " | ".join(str(c[h]) for h in HMMS) + f" | {sum(c.values())} |\n")
    fh.write("\n## Per-HMM totals\n\n| HMM | hits | MAGs |\n|---|---|---|\n")
    for h in HMMS:
        n_hits = sum(1 for k in per_hit if k[1] == h)
        n_mags = len({k[0] for k in per_hit if k[1] == h})
        fh.write(f"| {h} | {n_hits} | {n_mags} |\n")
print(f"Wrote {MD_OUT}")
