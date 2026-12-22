"""Guild table of the 49 MAGs (guild_calls_49.tsv) from the output of the guild cascade and guild_corrections.tsv.

The table was first compiled in several steps without a single script. This script was written afterwards and
replaces those steps. Run from the root of the repository, after ko_matrix_49.py and
metabolic_guild_assignment.py.
  GUILD_OUT  folder of the cascade output (default: 10_metabolic_guild_assignment/out)
The three fermenter types of the cascade are merged into one guild. The MAGs in guild_corrections.tsv take the guild
and the confidence given there, and all others take those of the cascade.
Output: 10_metabolic_guild_assignment/guild_calls_49.tsv
"""
import csv
import os

HERE = "10_metabolic_guild_assignment"
OUT = os.environ.get("GUILD_OUT", f"{HERE}/out")
IDS = "06_cohort_curation_and_the_analytical_subset/mag_ids_49.txt"
META = os.environ.get("LEHEN_ROOT", ".") + "/3_AZA_Final/01_ensemble_binning/_augmented_catalog/multibin_v5/INTEGRATED_METADATA_v5.tsv"
FERMENTERS = {"Mixed fermenter", "Saccharolytic fermenter", "AA/peptide fermenter"}
SCORES = {
    "pw_h2_meth": "methanogenesis_hydrogenotrophic", "pw_me_meth": "methanogenesis_methylotrophic",
    "pw_ma_meth": "methanogenesis_methylamine", "pw_ac_meth": "methanogenesis_aceticlastic",
    "pw_wlp": "homoacetogenesis_WLP", "pw_srb": "sulfate_reduction",
    "pw_ferm_sacc": "fermentation_saccharolytic", "pw_ferm_aa": "fermentation_proteolytic_AA",
    "pw_ferm_glyco": "fermentation_glycolytic", "pw_h2_metab": "hydrogen_metabolism",
    "pw_butyrate": "butyrate_metabolism", "pw_meoh_ox": "methanol_oxidation_bacterial",
    "pw_etoh_metab": "alcohol_metabolism_ethanol", "pw_meoh_metab": "alcohol_metabolism_methanol",
}


def read(path, key="mag_id"):
    with open(path, encoding="utf-8") as f:
        return {r[key]: r for r in csv.DictReader(f, delimiter="\t")}


ids = [l.strip() for l in open(IDS) if l.strip()]
assert len(ids) == 49, len(ids)
meta = read(META, "bin")
cascade = read(f"{OUT}/guild_calls_v5.tsv")
scores = read(f"{OUT}/pathway_confidence_v5.tsv")
corrections = read(f"{HERE}/guild_corrections.tsv")
assert set(corrections) <= set(ids)

rows = []
for m in ids:
    c = cascade[m]
    guild = "Fermenter" if c["guild"] in FERMENTERS else c["guild"]
    subguild, confidence = c["subguild"], c["confidence_tier"]
    if m in corrections:
        k = corrections[m]
        assert k["cascade_guild"] == guild, (m, k["cascade_guild"], guild)
        guild, subguild, confidence = k["assigned_guild"], "", k["confidence"]
    rows.append({"mag_id": m, "display_name": c["display_name"], "domain": meta[m]["domain"],
                 "gtdb_full": meta[m]["gtdbtk_classification"], "guild": guild, "subguild": subguild,
                 "confidence": confidence, **{s: scores[m][p] for s, p in SCORES.items()},
                 "n_polysac_cazyme": c["n_polysac_cazyme"], "n_merops_total": c["n_merops_total"]})

with open(f"{HERE}/guild_calls_49.tsv", "w", encoding="utf-8", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
print(f"{len(rows)} MAGs written, {len(corrections)} corrected")
