#!/usr/bin/env python3
import sys, os, csv, collections, argparse
from pathlib import Path

DEFAULT_TSV = (os.environ.get("LEHEN_ROOT", ".") + "/3_AZA_Final/03_annotation/v5/kofam_full/v5_kofam_full.tsv")
DEFAULT_OUT_DIR = (os.environ.get("LEHEN_ROOT", ".") + "/3_AZA_Final/03_annotation/v5/kofam_full")
DEFAULT_PROT_DIR = (os.environ.get("LEHEN_ROOT", ".") + "/3_AZA_Final/03_annotation/v5/per_mag_proteins")

def cohort_mags(prot_dir: str) -> list[str]:
    return sorted(p.stem for p in Path(prot_dir).glob("*.faa"))

def parse_detail_tsv(path: str):
    with open(path) as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 6:
                continue
            marker, gene, ko, thr, score, evalue = parts[:6]
            defn = parts[6] if len(parts) > 6 else ""
            passing = marker.strip() == "*"
            try:
                score_f = float(score)
            except ValueError:
                score_f = float("nan")
            try:
                evalue_f = float(evalue)
            except ValueError:
                evalue_f = float("nan")
            yield passing, gene.strip(), ko.strip(), thr.strip(), score_f, evalue_f, defn

def main(argv):
    ap = argparse.ArgumentParser()
    ap.add_argument("kofam_tsv", nargs="?", default=DEFAULT_TSV)
    ap.add_argument("out_dir", nargs="?", default=DEFAULT_OUT_DIR)
    ap.add_argument("--prot-dir", default=DEFAULT_PROT_DIR)
    args = ap.parse_args(argv)

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    cohort = cohort_mags(args.prot_dir)
    print(f"[parse] cohort: {len(cohort)} MAGs from {args.prot_dir}", file=sys.stderr)
    print(f"[parse] reading kofam detail-tsv: {args.kofam_tsv}", file=sys.stderr)

    counts = collections.defaultdict(lambda: collections.defaultdict(set))
    n_passing = 0
    n_total = 0

    long_path = out_dir / "v5_kofam_long.tsv"
    with long_path.open("w") as fout:
        fout.write("mag_id\tko\torf_id\tscore\tevalue\tdefinition\n")
        for passing, gene, ko, thr, score, evalue, defn in parse_detail_tsv(args.kofam_tsv):
            n_total += 1
            if not passing:
                continue
            n_passing += 1
            mag = gene.split("~", 1)[0] if "~" in gene else "?"
            counts[mag][ko].add(gene)
            fout.write(f"{mag}\t{ko}\t{gene}\t{score:.1f}\t{evalue:.2e}\t{defn}\n")

    all_kos = sorted({ko for d in counts.values() for ko in d})
    matrix_path = out_dir / "v5_kofam_ko_matrix.tsv"
    with matrix_path.open("w") as fout:
        fout.write("mag_id\t" + "\t".join(all_kos) + "\n")
        for mag in cohort:
            row = [mag] + [str(len(counts[mag][ko])) for ko in all_kos]
            fout.write("\t".join(row) + "\n")

    summary_path = out_dir / "v5_kofam_summary.md"
    with summary_path.open("w") as fout:
        fout.write("# Full kofam_scan on v5 cohort — summary\n\n")
        fout.write(f"- Total kofam_scan rows: {n_total:,}\n")
        fout.write(f"- Passing per-KO threshold: {n_passing:,}\n")
        fout.write(f"- Distinct KOs with at least one passing hit: {len(all_kos):,}\n")
        fout.write(f"- MAGs in cohort: {len(cohort)}\n")
        fout.write(f"- MAGs with at least one passing KO: {sum(1 for m in cohort if counts[m]):,}\n")
        fout.write("\n## KOs per MAG (distribution)\n\n")
        per_mag = sorted(((m, sum(len(g) for g in counts[m].values()), len(counts[m])) for m in cohort), key=lambda x: -x[1])
        fout.write("| MAG | total ORF→KO hits | distinct KOs |\n|---|---|---|\n")
        for mag, total_hits, ko_count in per_mag[:15]:
            fout.write(f"| `{mag}` | {total_hits} | {ko_count} |\n")
        if len(per_mag) > 15:
            fout.write(f"| ... (+ {len(per_mag) - 15} MAGs) | | |\n")

    print(f"[parse] wrote {matrix_path} ({len(cohort)}×{len(all_kos)})", file=sys.stderr)
    print(f"[parse] wrote {long_path} ({n_passing} passing rows)", file=sys.stderr)
    print(f"[parse] wrote {summary_path}", file=sys.stderr)

if __name__ == "__main__":
    main(sys.argv[1:])
