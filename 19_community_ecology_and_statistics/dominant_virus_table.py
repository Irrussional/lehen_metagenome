import os, re
import pandas as pd

ROOT = os.environ.get("LEHEN_ROOT", ".")
V = os.path.join(ROOT, "3_AZA_Final", "20_virome")
G = os.path.join(V, "2395_ geNomad-dual-assembly-results")
SW = os.environ.get("VIROME_SWEEP", os.path.join(ROOT, "3_AZA_Final", "09_virome", "sweep"))
OUT = os.path.join(SW, "tables")
CAT = os.path.join(ROOT, "3_AZA_Final", "07_gene_centric_diffabund", "catalogue_4asm")
os.makedirs(OUT, exist_ok=True)
DS = {"T1c": "1934", "T2": "1931", "T3": "1932", "T4": "1933"}
SAMPLE_TP = {"0003A": "T1", "0012A": "T2", "0026A": "T3", "0031A": "T4"}
TPS = ["T1", "T2", "T3", "T4"]

TEMPERATE = re.compile(r"integrase|excisionase|phage repressor|\bci repressor|repressor protein c|antirepressor|"
                       r"anti-repressor|mu transposase|\bmua\b", re.I)
T4LIKE = re.compile(r"uvsx|uvsy|endonuclease vii", re.I)
MU_STRUCT = re.compile(r"\bmu\b|mu-like", re.I)

m = pd.read_csv(os.path.join(V, "coverm", os.environ.get("VOTU_MATRIX", "coverm_contig_matrix_id95_T1-0003A.tsv")), sep="\t")
cols = {SAMPLE_TP[re.search(r"JMF-2412-08-(\d{4}A)", c).group(1)]: c for c in m.columns if c.endswith("Read Count")}
reads = m.set_index("Contig")[[cols[t] for t in TPS]]
reads.columns = TPS
share = reads / reads.sum() * 100

gene_rows, summ_rows = [], []
for pre, ds in DS.items():
    s = pd.read_csv(os.path.join(G, f"geNomad on dataset {ds}_ virus summary.tabular"), sep="\t")
    s["key"] = pre + "__" + s["seq_name"]
    summ_rows.append(s)
    g = pd.read_csv(os.path.join(G, f"geNomad on dataset {ds}_ virus genes.tabular"), sep="\t",
                    usecols=["gene", "annotation_description"])
    g["key"] = pre + "__" + g["gene"].str.rsplit("_", n=1).str[0]
    gene_rows.append(g)
summ = pd.concat(summ_rows).set_index("key")
desc = pd.concat(gene_rows).dropna(subset=["annotation_description"]).groupby("key")["annotation_description"].apply(list)

mem = pd.read_csv(os.path.join(V, "coverm", "votu_members.tsv"), sep="\t")
mem["members"] = mem["members"].str.split(",")

def norm(name):
    if name in summ.index:
        return name
    alt = re.sub(r"_provirus_(\d+)_(\d+)$", r"|provirus_\1_\2", name)
    return alt if alt in summ.index else None

def last_rank(tax):
    ranks = [x for x in str(tax).split(";") if x and x != "nan"]
    return ranks[-1] if ranks else ""

flags, unmatched = [], 0
for _, r in mem.iterrows():
    keys = [norm(x) for x in r["members"]]
    unmatched += sum(k is None for k in keys)
    keys = [k for k in keys if k]
    ann = [d for k in keys for d in desc.get(k, [])]
    provirus = any("provirus" in k for k in keys)
    temperate = sorted({d for d in ann if TEMPERATE.search(d)})
    t4 = sorted({d for d in ann if T4LIKE.search(d)})
    evidence = ("integrated (provirus call)" if provirus else "temperate genes" if temperate
                else "T4-like, no temperate genes" if t4 else "unresolved")
    flags.append({
        "votu_rep": r["votu_rep"], "rep_len": r["rep_len"], "provirus": provirus,
        "dtr": any(summ.at[k, "topology"] == "DTR" for k in keys),
        "taxonomy": last_rank(summ.at[keys[0], "taxonomy"]) if keys else "",
        "temperate_genes": "; ".join(temperate), "t4_like_genes": "; ".join(t4),
        "mu_structural": any(MU_STRUCT.search(d) for d in ann), "evidence": evidence,
    })
fl = pd.DataFrame(flags).set_index("votu_rep")
assert unmatched == 0, f"{unmatched} member names without a geNomad record"

sh = share.join(fl, how="left")
life = pd.DataFrame({cls: [sh.loc[sh["evidence"] == cls, t].sum() for t in TPS]
                     for cls in ["integrated (provirus call)", "temperate genes", "T4-like, no temperate genes", "unresolved"]},
                    index=TPS)
life["integrated_or_temperate"] = life["integrated (provirus call)"] + life["temperate genes"]
life["dtr_complete"] = [sh.loc[sh["dtr"], t].sum() for t in TPS]
life = life.round(2)
life.to_csv(os.path.join(OUT, "lifestyle_share_by_timepoint.tsv"), sep="\t", index_label="timepoint")

el = pd.read_csv(os.path.join(SW, "element_table.tsv"), sep="\t")
GROUP = {"T3__NODE_171": "T3 phage", "T4__NODE_146": "T3 phage",
         "T2__NODE_783": "T2 phage", "T3__NODE_268": "T2 phage", "T2__NODE_3791": "T2 phage",
         "T2__NODE_4072": "T2 phage", "T4__NODE_1034": "T2 phage", "T3__NODE_2601": "T2 phage",
         "T3__NODE_126": "NODE_126/483 phage", "T2__NODE_483": "NODE_126/483 phage"}
rep_of = {v: next((c for c in reads.index if c == v or c.startswith(v + "_length")), None) for v in el["votu"]}
assert all(rep_of.values()), [k for k, v in rep_of.items() if not v]
el["rep"] = el["votu"].map(rep_of)
el["genome"] = el["votu"].map(lambda v: GROUP.get(v, v.split("__")[1]))
ratio = pd.read_csv(os.path.join(SW, "figures", "virus_host_copy_ratio.tsv"), sep="\t")
ratio["genome"] = ratio["element"].str.extract(r"^(T2 phage|T3 phage|NODE_126/483 phage|NODE_\d+|5 kb element)")[0]
ratio = ratio.set_index("genome")
ORDER = ["integrated (provirus call)", "temperate genes", "T4-like, no temperate genes", "unresolved"]

rows = []
for gname, grp in el.groupby("genome", sort=False):
    f = fl.loc[grp["rep"]]
    row = {
        "genome": gname, "vOTUs": len(grp), "rep_length_bp": int(f["rep_len"].sum()),
        "dtr_complete": bool(f["dtr"].any()),
        "taxonomy": next((x for x in f["taxonomy"] if x), ""),
        "lifestyle_evidence": min(f["evidence"], key=ORDER.index),
        "temperate_genes": "; ".join(sorted({x for s in f["temperate_genes"] for x in s.split("; ") if x})),
        "t4_like_genes": "; ".join(sorted({x for s in f["t4_like_genes"] for x in s.split("; ") if x})),
        "mu_structural_genes": bool(f["mu_structural"].any()),
        "host": grp["host"].iloc[0], "host_evidence": grp["evidence"].iloc[0],
    }
    for t in TPS:
        row[f"pct_viral_{t}"] = round(share.loc[grp["rep"], t].sum(), 2)
    for t in TPS:
        v = ratio.at[gname, f"ratio_{t}"] if gname in ratio.index else None
        row[f"copy_ratio_{t}"] = round(v, 3) if v is not None and pd.notna(v) else None
    rows.append(row)
dom = pd.DataFrame(rows)
dom["peak_pct_viral"] = dom[[f"pct_viral_{t}" for t in TPS]].max(axis=1)
dom = dom.sort_values("peak_pct_viral", ascending=False).drop(columns="peak_pct_viral")
dom.to_csv(os.path.join(OUT, "dominant_viruses.tsv"), sep="\t", index=False)

pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40); pd.set_option("display.max_colwidth", 60)
print("\nLIFESTYLE EVIDENCE (% of viral reads)\n", life)
show = ["genome", "rep_length_bp", "dtr_complete", "taxonomy", "lifestyle_evidence", "temperate_genes", "t4_like_genes"] + \
       [f"pct_viral_{t}" for t in TPS] + [f"copy_ratio_{t}" for t in TPS]
print("\nDOMINANT GENOMES\n", dom[show].to_string(index=False))
