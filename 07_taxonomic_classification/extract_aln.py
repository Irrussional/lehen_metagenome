import csv, gzip, glob, os
B = os.environ.get("LEHEN_ROOT", ".")
GT = B + "/3_AZA_Final/02_taxonomy/gtdbtk_r226_GLX"
META = B + "/3_AZA_Final/01_ensemble_binning/_augmented_catalog/multibin_v5/v5clean_metadata.csv"
HERE = os.path.dirname(os.path.abspath(__file__))
IDS = os.path.join(HERE, "..", "06_cohort_curation_and_the_analytical_subset", "mag_ids_49.txt")
cohort = {l.strip() for l in open(IDS) if l.strip()}
assert len(cohort) == 49, len(cohort)
meta = {r["bin"]: r for r in csv.DictReader(open(META, encoding="utf-8"))}
log = []
for marker in ("bac120", "ar53"):
    seqs = {}
    for f in sorted(glob.glob(GT + "/**/gtdbtk.%s.user_msa.fasta.gz" % marker, recursive=True)):
        name = None
        for line in gzip.open(f, "rt"):
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]; seqs.setdefault(name, [])
            elif name in seqs and not seqs.get(name + "#done"):
                seqs[name].append(line)
        for k in [k for k in seqs if not k.endswith("#done")]:
            seqs[k + "#done"] = True
    seqs = {k: "".join(v) for k, v in seqs.items() if not k.endswith("#done")}
    keep = sorted(k for k in seqs if k in cohort)
    L = {len(seqs[k]) for k in keep}
    assert len(L) == 1, L
    with open(os.path.join(HERE, "%s_49.faa" % marker), "w") as fo:
        for k in keep:
            fo.write(">%s\n%s\n" % (k, seqs[k]))
    for k in keep:
        s = seqs[k]; gap = (s.count("-") + s.count("X")) / len(s)
        log.append("%s\t%s\t%s\t%.1f%% gaps" % (marker, k, meta.get(k, {}).get("display_name", "?"), 100 * gap))
    log.append("%s: %d genomes, %d columns" % (marker, len(keep), L.pop()))
missing = cohort - {l.split("\t")[1] for l in log if "\t" in l}
log.append("cohort genomes in neither alignment: %s" % (sorted(missing) or "none"))
open(os.path.join(HERE, "aln_summary.txt"), "w", encoding="utf-8").write("\n".join(log) + "\n")
print("\n".join(l for l in log if "\t" not in l))
