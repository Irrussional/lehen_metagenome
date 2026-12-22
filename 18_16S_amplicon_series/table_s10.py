"""Table S10: the 24 16S rRNA gene amplicon libraries of the sump water of LESP-001A, from sample_metadata.csv.
Run from the root of the repository. Output: 18_16S_amplicon_series/table_s10.tsv"""
import csv
rows = [r for r in csv.DictReader(open("18_16S_amplicon_series/sample_metadata.csv", encoding="utf-8")) if r["well"] == "LESP-001A"]
assert len(rows) == 24, len(rows)
with open("18_16S_amplicon_series/table_s10.tsv", "w", encoding="utf-8", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["Library", "Sequencing run", "Well", "Sampling date", "Sampling label", "Replicate", "Sample type"])
    for r in rows:
        w.writerow([r["library"], r["run"], r["well"], r["date"], r["sampling_label"], r["replicate"], r["sample_type"].replace("_", " ")])
print("wrote 18_16S_amplicon_series/table_s10.tsv:", len(rows), "libraries")
