#!/usr/bin/env python3
from __future__ import annotations
import os

import argparse
import csv
import json
import re
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable

V5_ANN = Path((os.environ.get("LEHEN_ROOT", ".") + "/3_AZA_Final/03_annotation/v5"))
KO_MATRIX = Path(__file__).resolve().parent / "out" / "ko_matrix_49.tsv"   # written by ko_matrix_49.py
KO_LONG = V5_ANN / "kofam_full" / "v5_kofam_long.tsv"
KO_FULL = V5_ANN / "kofam_full" / "v5_kofam_full.tsv"
ADDED_KOFAM = Path(__file__).resolve().parent / "added_contigs_kofam.tsv"
GENOMES = Path(os.environ.get("GENOMES", os.environ.get("LEHEN_ROOT", ".") + "/3_AZA_Final/01_ensemble_binning/_curation_clean49f_2026-12-08/genomes_clean49g"))
# Wood-Ljungdahl KOs: a hit of at least WLP_NEAR x the KofamScan threshold (E <= WLP_EMAX) counts as present (SI section 5)
WLP_KOS = ("K01938", "K01491", "K00297", "K14138", "K00193", "K00194", "K00197", "K00198")
WLP_NEAR, WLP_EMAX = 0.8, 1e-30
# MAGs whose mtaB hit is a partial fragment and which are not counted as methanol handlers
DROPPED_METHANOL_HANDLERS = {"0039A__spades_concoct__15"}   # JAAYFZ01
PEPTIDE_ABC = ("K15580", "K02031", "K02032", "K02033", "K02034", "K02035")   # oppA, Dpp/Nik peptide ABC
PANEL_HITS = V5_ANN / "panel_hits_filtered.tsv"
METHYL_HMM_DIR = Path(__file__).resolve().parent.parent / "11_custom_hmm_searches_for_methanol_handling_genes"   # written by search_mtaC_MT-II.sh
PANEL_PROFILES = ("mtaB_bac", "mtvB", "mtoB", "methanol_ADH", "ethanol_ADH", "PF00107_ADH_zinc_N", "PF00465_Fe_ADH")   # as in parse_v5_hmm_hits.py
HMM_EMAX = 1e-10   # retained hits of the custom profiles (Table S3)
HYDDB = V5_ANN / "hyddb_calls.tsv"
MEROPS_HITS = V5_ANN / "merops_hits.tsv"
DBCAN_DIR = V5_ANN / "dbcan_per_mag"
META = Path((os.environ.get("LEHEN_ROOT", ".") + "/3_AZA_Final/01_ensemble_binning/_augmented_catalog/multibin_v5/INTEGRATED_METADATA_v5.tsv"))
FP_RULES = Path(__file__).resolve().parent / "false_positives.md"

OUT_DIR = Path(os.environ.get("GUILD_OUT", str(Path(__file__).resolve().parent / "out")))
PATHWAY_OUT = OUT_DIR / "pathway_confidence_v5.tsv"
GUILD_OUT = OUT_DIR / "guild_calls_v5.tsv"
TRACE_DIR = OUT_DIR / "cascade_traces"

@dataclass
class MagEvidence:
    mag_id: str
    classification: str = ""
    display_name: str = ""
    tier: str = ""
    completeness: float = 0.0
    contamination: float = 0.0
    aerobic_contaminant: bool = False
    retained_with_caveat: bool = False
    kos: dict[str, int] = field(default_factory=dict)
    custom_hmms: dict[str, int] = field(default_factory=dict)
    hyddb: list[dict] = field(default_factory=list)
    merops: dict[str, int] = field(default_factory=dict)
    cazyme: dict[str, int] = field(default_factory=dict)

    def has_ko(self, ko: str, min_count: int = 1) -> bool:
        return self.kos.get(ko, 0) >= min_count

    def has_custom(self, hmm: str, min_count: int = 1) -> bool:
        return self.custom_hmms.get(hmm, 0) >= min_count

    def hyddb_classes(self) -> set[str]:
        return {h["hyddb_class"] for h in self.hyddb if h.get("hyddb_class")}

@dataclass
class PathwayCall:
    pathway: str
    confidence: int
    reasons: list[str] = field(default_factory=list)
    suppressions: list[str] = field(default_factory=list)
    subtype: str = ""
    module_id: str = ""
    module_kos_present: int = 0
    module_kos_total: int = 0

    @property
    def module_completeness(self) -> float:
        if self.module_kos_total == 0:
            return 0.0
        return self.module_kos_present / self.module_kos_total

KEGG_MODULES = {
    "M00567": {
        "name": "Methanogenesis, CO2 => methane (hydrogenotrophic)",
        "kos": ["K00200","K00201","K00202","K00203",
                "K00577","K00578","K00579","K00580","K00581","K00582","K00583","K00584",
                "K03388","K03389","K03390",
                "K00399"],
    },
    "M00357": {
        "name": "Methanogenesis, acetate => methane (aceticlastic)",
        "kos": ["K00192","K00193","K00194","K00197",
                "K00925","K00625",
                "K00399"],
    },
    "M00356": {
        "name": "Methanogenesis, methanol => methane (methylotrophic)",
        "kos": ["K04480","K14080","K14081",
                "K00399"],
    },
    "M00563": {
        "name": "Methanogenesis, methylamines => methane",
        "kos": ["K14082","K14083","K16177","K16176",
                "K00399"],
    },
    "M00377": {
        "name": "Reductive acetyl-CoA pathway (Wood-Ljungdahl)",
        "kos": ["K01938",
                "K01491",
                "K00297",
                "K00198","K05299",
                "K00194","K00197","K00193"],
    },
    "M00596": {
        "name": "Dissimilatory sulfate reduction, sulfate => H2S",
        "kos": ["K00958",
                "K00394","K00395",
                "K11180","K11181"],
    },
    "M00001": {
        "name": "Glycolysis (Embden-Meyerhof), glucose => pyruvate",
        "kos": ["K00844","K12407","K00845",
                "K01810","K06859","K13810","K15916",
                "K00850","K16370","K21071","K00918",
                "K01623","K01624","K11645","K16305","K16306",
                "K01803","K01796",
                "K00134","K00150",
                "K00927",
                "K01834","K15633","K15634","K15635",
                "K01689",
                "K00873","K12406"],
    },
}

def module_completeness(module_id: str, ev: 'MagEvidence') -> tuple[int, int]:
    if module_id not in KEGG_MODULES:
        return (0, 0)
    kos = KEGG_MODULES[module_id]["kos"]
    n_present = sum(1 for k in kos if ev.has_ko(k))
    return (n_present, len(kos))

@dataclass
class GuildCall:
    mag_id: str
    guild: str
    subguild: str = ""
    confidence_tier: str = ""
    inheritance_used: bool = False
    inheritance_level: str = ""
    display_name: str = ""
    completeness: float = 0.0
    completeness_tier: str = ""
    completeness_flag: str = ""

def load_metadata(path: Path) -> dict[str, MagEvidence]:
    out: dict[str, MagEvidence] = {}
    with path.open(encoding="utf-8") as f:
        rdr = csv.DictReader(f, delimiter='\t')
        for r in rdr:
            mag = r["bin"]
            ev = MagEvidence(
                mag_id=mag,
                classification=r.get("gtdbtk_classification", "").strip(),
                display_name=r.get("display_name", "").strip() or _fallback_display(r.get("gtdbtk_classification", "")),
                tier=r.get("cohort_role", "").strip(),
                completeness=_safe_float(r.get("completeness", "0")),
                contamination=_safe_float(r.get("contamination", "0")),
                aerobic_contaminant=(r.get("aerobic_contaminant", "FALSE") == "TRUE"),
                retained_with_caveat=(r.get("retained_with_caveat", "FALSE") == "TRUE"),
            )
            out[mag] = ev
    return out

def _safe_float(s: str) -> float:
    try:
        return float(s)
    except (ValueError, TypeError):
        return 0.0

def load_ko_matrix(path: Path, evidence: dict[str, MagEvidence]) -> None:
    if not path.exists():
        print(f"[load_ko_matrix] {path} not found; skipping (cascade will see empty KO data)", file=sys.stderr)
        return
    with path.open(encoding="utf-8") as f:
        rdr = csv.reader(f, delimiter='\t')
        header = next(rdr)
        kos = header[1:]
        for row in rdr:
            mag, *vals = row
            if mag not in evidence:
                continue
            for ko, v in zip(kos, vals):
                try:
                    n = int(v)
                except ValueError:
                    n = 0
                if n:
                    evidence[mag].kos[ko] = n

def load_curated_contigs(genomes: Path) -> dict[str, set[str]]:
    """Contigs of each curated MAG. Annotation hits on contigs removed during curation are not counted."""
    if not genomes.is_dir():
        sys.exit(f"[load_curated_contigs] {genomes} not found")
    keep = {}
    for fa in genomes.glob("*.fa"):
        with fa.open(encoding="utf-8") as f:
            keep[fa.stem] = {l[1:].split()[0] for l in f if l.startswith(">")}
    return keep

def on_curated_contig(mag: str, orf: str, keep: dict[str, set[str]]) -> bool:
    """True for a gene on a contig of the curated MAG, and for every gene of a representative outside the 49."""
    return mag not in keep or orf.rsplit("_", 1)[0] in keep[mag]

def load_wlp_near_threshold(paths: list[Path], keep: dict[str, set[str]], evidence: dict[str, MagEvidence]) -> None:
    """Count a Wood-Ljungdahl KO as present when its best hit on the MAG's curated contigs
    scores >= WLP_NEAR x the KofamScan threshold at E <= WLP_EMAX. Reads KofamScan detail tables (gene = MAG~contig_orf)."""
    added = 0
    for path in paths:
        if not path.exists():
            print(f"[load_wlp_near_threshold] {path} not found; skipping", file=sys.stderr)
            continue
        with path.open(encoding="utf-8") as f:
            for line in f:
                c = line.rstrip("\n").split("\t")
                if len(c) < 6 or c[2] not in WLP_KOS or c[3] in ("", "-"):
                    continue
                mag, _, orf = c[1].partition("~")
                ev = evidence.get(mag)
                if ev is None or ev.kos.get(c[2]):
                    continue
                if mag not in keep or not on_curated_contig(mag, orf, keep):
                    continue
                if float(c[4]) >= WLP_NEAR * float(c[3]) and float(c[5]) <= WLP_EMAX:
                    ev.kos[c[2]] = 1
                    added += 1
    print(f"[load_wlp_near_threshold] {added} Wood-Ljungdahl KO calls added at >= {WLP_NEAR}x threshold", file=sys.stderr)

def load_custom_hmms(panel_path: Path, methyl_dir: Path, keep: dict[str, set[str]], evidence: dict[str, MagEvidence]) -> None:
    def count(mag: str, hmm: str, orf: str) -> None:
        if mag in evidence and on_curated_contig(mag, orf, keep):
            evidence[mag].custom_hmms[hmm] = evidence[mag].custom_hmms.get(hmm, 0) + 1

    with panel_path.open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter='\t'):
            if r["hmm"] in PANEL_PROFILES:
                count(r["genome"], r["hmm"], r["protein_id"])
    for profile in ("mtaC", "MT-II_bacterial"):
        with (methyl_dir / f"{profile}_hits.tbl").open(encoding="utf-8") as f:
            for line in f:
                if line.startswith("#"):
                    continue
                parts = line.split()
                if float(parts[4]) <= HMM_EMAX:
                    mag, orf = parts[0].split("~", 1)
                    count(mag, profile, orf)

def load_hyddb(path: Path, keep: dict[str, set[str]], evidence: dict[str, MagEvidence]) -> None:
    with path.open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter='\t'):
            mag = r["mag_id"]
            if mag in evidence and on_curated_contig(mag, r["orf_id"], keep):
                evidence[mag].hyddb.append(dict(r))

def load_merops(path: Path, keep: dict[str, set[str]], evidence: dict[str, MagEvidence]) -> None:
    """Hits per MEROPS family, as counted by run_merops_v5.sh, on the curated contigs."""
    with path.open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter='\t'):
            mag, fam = r["mag_id"], r["family_code"]
            if mag in evidence and fam and fam != "-" and on_curated_contig(mag, r["orf_id"], keep):
                evidence[mag].merops[fam] = evidence[mag].merops.get(fam, 0) + 1

def load_dbcan(folder: Path, keep: dict[str, set[str]], evidence: dict[str, MagEvidence]) -> None:
    """Genes per CAZyme family (two dbCAN tools or more), as counted by run_dbcan_v5_parallel.sh, on the curated contigs."""
    for mag, ev in evidence.items():
        with (folder / mag / "overview.tsv").open(encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter='\t'):
                fam = (r["Recommend Results"] or "").strip()
                if int(r["#ofTools"]) < 2 or fam in ("", "-", "#N/A") or not on_curated_contig(mag, r["Gene ID"], keep):
                    continue
                fam = fam.split(",")[0].split("+")[0].split("(")[0].strip()
                if fam:
                    ev.cazyme[fam] = ev.cazyme.get(fam, 0) + 1

def parse_false_positives(path: Path) -> dict:
    rules = {
        "raw_md": path.read_text() if path.exists() else "",
        "ko_suppress": {
            "K00925": "ack standalone — suppress aceticlastic without pta + mcrA",
            "K00297": "metF standalone — suppress WLP without CODH + MeTr",
            "K04069": "pflA (pyruvate formate-lyase activating enzyme), not a Stickland marker",
            "K13953": "Moorella MtaB false positive (radical SAM)",
            "K14083": "MttB — bacterial TMA demethylase != methanogenesis without McrA",
            "K04480": "KEGG mtaB → archaeal canonical only; bacterial carriers via mtaB_bac HMM",
        },
    }
    return rules

def _attach_module(pc: PathwayCall, module_id: str, ev: MagEvidence) -> PathwayCall:
    n, total = module_completeness(module_id, ev)
    pc.module_id = module_id
    pc.module_kos_present = n
    pc.module_kos_total = total
    return pc

def score_methanogenesis_hydrogenotrophic(ev: MagEvidence, fp: dict) -> PathwayCall:
    pc = PathwayCall(pathway="methanogenesis_hydrogenotrophic", confidence=0)
    _attach_module(pc, "M00567", ev)
    fwd_kos = ["K00200","K00201","K00202","K00203"]
    mtr_kos = ["K00577","K00578","K00579","K00580","K00581","K00582","K00583","K00584"]
    hdr_kos = ["K03388","K03389","K03390","K11260"]
    fwd_hit = sum(1 for k in fwd_kos if ev.has_ko(k))
    mtr_hit = sum(1 for k in mtr_kos if ev.has_ko(k))
    hdr_hit = sum(1 for k in hdr_kos if ev.has_ko(k))
    mcr = ev.has_ko("K00399")
    if mcr and fwd_hit >= 3 and mtr_hit >= 6 and hdr_hit >= 3:
        pc.confidence = 3
        pc.reasons.append(f"Mcr+Fwd({fwd_hit}/4)+Mtr({mtr_hit}/8)+Hdr({hdr_hit}/4)")
    elif mcr and (fwd_hit >= 2 or mtr_hit >= 4):
        pc.confidence = 2
        pc.reasons.append(f"Mcr+partial Fwd/Mtr (Fwd {fwd_hit}/4, Mtr {mtr_hit}/8)")
    elif mcr:
        pc.confidence = 1
        pc.reasons.append(f"Mcr present but Fwd/Mtr sparse")
    else:
        pc.reasons.append("no Mcr (K00399)")
    return pc

def score_methanogenesis_aceticlastic(ev: MagEvidence, fp: dict) -> PathwayCall:
    pc = PathwayCall(pathway="methanogenesis_aceticlastic", confidence=0)
    _attach_module(pc, "M00357", ev)
    mcr = ev.has_ko("K00399")
    # ACDS: at least three of cdhA (K00192), cdhC (K00193), cdhD (K00194), cdhE (K00197)
    cdh_kos = ["K00192","K00193","K00194","K00197"]
    cdh_hit = sum(1 for k in cdh_kos if ev.has_ko(k))
    pta = ev.has_ko("K00625") or ev.has_ko("K13788")
    ack = ev.has_ko("K00925")
    if mcr and cdh_hit >= 3 and pta and ack:
        pc.confidence = 3
        pc.reasons.append(f"Mcr + cdh ({cdh_hit} of A, C, D, E) + pta + ack")
    elif mcr and cdh_hit >= 3 and (pta or ack):
        pc.confidence = 2
        pc.reasons.append(f"Mcr + cdh ({cdh_hit} of A, C, D, E) + {'pta' if pta else 'ack'}")
    if not mcr and ack:
        pc.suppressions.append(fp["ko_suppress"]["K00925"])
    return pc

def score_methanogenesis_methylotrophic(ev: MagEvidence, fp: dict) -> PathwayCall:
    pc = PathwayCall(pathway="methanogenesis_methylotrophic", confidence=0)
    _attach_module(pc, "M00356", ev)
    mcr = ev.has_ko("K00399")
    mtaB_arc = ev.has_ko("K04480")
    mtaC_arc = ev.has_ko("K14081")
    mtaA_arc = ev.has_ko("K14080")
    if mcr and mtaB_arc and mtaC_arc and mtaA_arc:
        pc.confidence = 3
        pc.reasons.append("Mcr + archaeal MtaABC")
    elif mcr and mtaB_arc:
        pc.confidence = 2
        pc.reasons.append("Mcr + MtaB; partial MtaABC")
    elif mcr:
        pc.confidence = 1
        pc.reasons.append("Mcr only; methylotrophic backbone weak")
    return pc

def score_methanogenesis_methylamine(ev: MagEvidence, fp: dict) -> PathwayCall:
    pc = PathwayCall(pathway="methanogenesis_methylamine", confidence=0)
    _attach_module(pc, "M00563", ev)
    mcr = ev.has_ko("K00399")
    mttb = ev.has_ko("K14083") or ev.has_custom("mtvB") or ev.has_custom("mtoB")
    if mcr and mttb:
        pc.confidence = 3
        pc.reasons.append("Mcr + MttB / MtvB / MtoB")
    elif mttb and not mcr:
        pc.confidence = 1
        pc.suppressions.append(fp["ko_suppress"]["K14083"])
    return pc

def score_methanol_oxidation_bacterial(ev: MagEvidence, fp: dict) -> PathwayCall:
    pc = PathwayCall(pathway="methanol_oxidation_bacterial", confidence=0)
    if ev.mag_id in DROPPED_METHANOL_HANDLERS:
        pc.suppressions.append("partial mtaB fragment; not counted as a methanol handler")
        return pc
    mtaB = ev.has_custom("mtaB_bac")
    mtaC = ev.has_custom("mtaC")
    mt2 = ev.has_custom("MT-II_bacterial")
    if mtaB and mtaC and mt2:
        pc.confidence = 3
        pc.reasons.append("mtaB + mtaC + bacterial MT-II (custom HMM panel)")
    elif mtaB and mtaC:
        pc.confidence = 2
        pc.reasons.append("mtaB + mtaC (custom HMM panel)")
    elif mtaB:
        pc.confidence = 1
        pc.reasons.append("mtaB only")
    return pc

def score_homoacetogenesis_WLP(ev: MagEvidence, fp: dict) -> PathwayCall:
    pc = PathwayCall(pathway="homoacetogenesis_WLP", confidence=0)
    _attach_module(pc, "M00377", ev)
    mcr = ev.has_ko("K00399")
    dsr = score_sulfate_reduction(ev, fp).confidence >= 2
    fhs = ev.has_ko("K01938")
    methyl = sum(1 for k in ["K01938","K01491","K00297"] if ev.has_ko(k))
    acs = ev.has_ko("K14138") or ev.has_ko("K00193")
    carbonyl = int(acs) + sum(1 for k in ["K00194","K00197","K00198"] if ev.has_ko(k))
    if mcr or dsr:
        if mcr:
            pc.suppressions.append("McrA present → methanogen, not homoacetogen")
        if dsr:
            pc.suppressions.append("sulfate or sulfur reduction score 2 or more → respirer, not homoacetogen")
        return pc
    if fhs and methyl >= 2 and acs and carbonyl >= 3:
        pc.confidence = 3
        pc.reasons.append(f"WLP confirmed: FHS + methyl {methyl}/3 + AcsB + carbonyl {carbonyl}/4")
    elif fhs and methyl >= 2 and acs:
        pc.confidence = 2
        pc.reasons.append(f"WLP likely: FHS + methyl {methyl}/3 + AcsB + carbonyl {carbonyl}/4")
    elif acs:
        pc.confidence = 1
        pc.reasons.append(f"AcsB without the complete methyl branch (FHS {fhs}, methyl {methyl}/3)")
    elif methyl >= 2 and carbonyl >= 2:
        pc.confidence = 1
        pc.suppressions.append("methyl and carbonyl genes without AcsB: THF cycle, not a Wood-Ljungdahl call")
    elif carbonyl >= 2:
        pc.confidence = 1
        pc.reasons.append(f"carbonyl only ({carbonyl}/4); methyl branch absent")
    return pc

def score_sulfate_reduction(ev: MagEvidence, fp: dict) -> PathwayCall:
    pc = PathwayCall(pathway="sulfate_reduction", confidence=0)
    _attach_module(pc, "M00596", ev)
    dsrA = ev.has_ko("K11180")
    dsrB = ev.has_ko("K11181")
    aprA = ev.has_ko("K00394")
    aprB = ev.has_ko("K00395")
    sat = ev.has_ko("K00958")
    desulfo_clade = "Desulfo" in ev.classification
    if dsrA and dsrB and sat and (aprA or aprB):
        pc.confidence = 3
        pc.reasons.append("dsrAB + sat + apr")
    elif dsrA and dsrB and sat:
        pc.confidence = 2
        pc.reasons.append("dsrAB + sat (apr partial — common in Desulfo* clade)")
    elif dsrA and dsrB and desulfo_clade:
        pc.confidence = 2
        pc.reasons.append("dsrAB + Desulfo* clade taxonomy (apr/sat absent)")
    elif dsrA and dsrB and (aprA or aprB):
        pc.confidence = 2
        pc.reasons.append("dsrAB + apr (sat absent)")
    elif not (dsrA or dsrB) and all(ev.has_ko(k) for k in ("K08352", "K16293", "K16294")) \
            and any("_Group_1" in (h.get("hyddb_subclass") or "") for h in ev.hyddb):
        pc.confidence = 2
        pc.reasons.append("psrABC + [NiFe] group 1 hydrogenase, no dsrAB: polysulfide respiration")
    elif dsrA or dsrB:
        pc.confidence = 1
        pc.suppressions.append("dsrA-alone or dsrB-alone — register-suppressed unless Desulfo-clade")
    return pc

def score_hydrogen_metabolism(ev: MagEvidence, fp: dict) -> PathwayCall:
    pc = PathwayCall(pathway="hydrogen_metabolism", confidence=0)
    classes = ev.hyddb_classes()
    if classes:
        pc.confidence = 3 if len(classes) >= 2 else 2
        pc.reasons.append(f"HydDB classes: {','.join(sorted(classes))}")
    return pc

def score_alcohol_methanol(ev: MagEvidence, fp: dict) -> PathwayCall:
    pc = PathwayCall(pathway="alcohol_metabolism_methanol", confidence=0)
    if ev.has_custom("methanol_ADH"):
        pc.confidence = 1
        pc.reasons.append("methanol_ADH custom HMM hit; substrate specificity pending docking")
    return pc

def score_alcohol_ethanol(ev: MagEvidence, fp: dict) -> PathwayCall:
    pc = PathwayCall(pathway="alcohol_metabolism_ethanol", confidence=0)
    adh = ev.has_custom("ethanol_ADH") or ev.has_ko("K04072")
    if adh:
        pc.confidence = 2 if ev.has_ko("K04072") else 1
        pc.reasons.append("ethanol_ADH or adhE (K04072)")
    return pc

def score_butyrate(ev: MagEvidence, fp: dict) -> PathwayCall:
    pc = PathwayCall(pathway="butyrate_metabolism", confidence=0)
    # Butyrate axis of Table S2 as run: K01692 is echA (enoyl-CoA hydratase), not crt (K01715). The guild rule for
    # syntrophic butyrate oxidisers in collapse_to_guild uses crt K01715.
    chain = sum(1 for k in ["K00626","K00074","K01692","K00248","K00929","K00634"] if ev.has_ko(k))
    if chain >= 5:
        pc.confidence = 3
        pc.reasons.append(f"butyrate chain ({chain}/6 thlA/hbd/echA/bcd/buk/ptb)")
    elif chain >= 3:
        pc.confidence = 2
        pc.reasons.append(f"partial butyrate chain ({chain}/6)")
    elif chain >= 1:
        pc.confidence = 1
    return pc

def polysac_families(ev: MagEvidence) -> set[str]:
    return {f for f, n in ev.cazyme.items() if n > 0 and f.startswith(("GH", "PL", "CE"))}

def score_fermentation_saccharolytic(ev: MagEvidence, fp: dict) -> PathwayCall:
    pc = PathwayCall(pathway="fermentation_saccharolytic", confidence=0)
    polysac = {f for f, n in ev.cazyme.items() if n > 0 and (f.startswith("GH") or f.startswith("PL") or f.startswith("CE"))}
    if len(polysac) >= 10:
        pc.confidence = 3
        pc.reasons.append(f"CAZyme polysaccharide families: {len(polysac)}")
    elif len(polysac) >= 5:
        pc.confidence = 2
    elif len(polysac) >= 1:
        pc.confidence = 1
    return pc

def score_fermentation_proteolytic(ev: MagEvidence, fp: dict) -> PathwayCall:
    pc = PathwayCall(pathway="fermentation_proteolytic_AA", confidence=0)
    polysac = {f for f, n in ev.cazyme.items() if n > 0 and (f.startswith("GH") or f.startswith("PL") or f.startswith("CE"))}
    merops_n = sum(ev.merops.values())
    opp_nik = any(ev.has_ko(k) for k in PEPTIDE_ABC)
    if len(polysac) <= 7 and merops_n >= 30 and opp_nik:
        pc.confidence = 3
        pc.reasons.append(f"low CAZy ({len(polysac)}) + high MEROPS ({merops_n}) + Opp/Nik")
    elif len(polysac) <= 7 and merops_n >= 15:
        pc.confidence = 2
    elif len(polysac) <= 7:
        pc.confidence = 1
    return pc

def score_fermentation_glycolytic(ev: MagEvidence, fp: dict) -> PathwayCall:
    pc = PathwayCall(pathway="fermentation_glycolytic", confidence=0)
    _attach_module(pc, "M00001", ev)
    glycolysis = ["K00844","K00873","K01624","K01803","K01810","K00134","K00150","K00927","K01689","K00850"]
    n = sum(1 for k in glycolysis if ev.has_ko(k))
    if n >= 8:
        pc.confidence = 3
    elif n >= 5:
        pc.confidence = 2
    elif n >= 2:
        pc.confidence = 1
    pc.reasons.append(f"glycolysis KOs: {n}/{len(glycolysis)}")
    return pc

PATHWAY_SCORERS = [
    score_methanogenesis_hydrogenotrophic,
    score_methanogenesis_aceticlastic,
    score_methanogenesis_methylotrophic,
    score_methanogenesis_methylamine,
    score_methanol_oxidation_bacterial,
    score_homoacetogenesis_WLP,
    score_sulfate_reduction,
    score_hydrogen_metabolism,
    score_alcohol_methanol,
    score_alcohol_ethanol,
    score_butyrate,
    score_fermentation_saccharolytic,
    score_fermentation_proteolytic,
    score_fermentation_glycolytic,
]

def collapse_to_guild(mag_id: str, calls: dict[str, PathwayCall], ev: MagEvidence) -> GuildCall:
    has_h2_full = calls["methanogenesis_hydrogenotrophic"].confidence == 3
    has_meoh_full = calls["methanogenesis_methylotrophic"].confidence == 3
    has_aceti_full = calls["methanogenesis_aceticlastic"].confidence == 3
    has_methylamine_full = calls["methanogenesis_methylamine"].confidence == 3
    has_methyl_class_full = has_meoh_full or has_methylamine_full
    n_distinct_full = sum([has_h2_full, has_aceti_full, has_methyl_class_full])

    has_h2_likely = calls["methanogenesis_hydrogenotrophic"].confidence >= 2
    has_meoh_likely = calls["methanogenesis_methylotrophic"].confidence >= 2
    has_aceti_likely = calls["methanogenesis_aceticlastic"].confidence >= 2
    has_methylamine_likely = calls["methanogenesis_methylamine"].confidence >= 2

    if n_distinct_full >= 2:
        return GuildCall(mag_id, "Versatile methanogen", confidence_tier="confirmed")
    if has_aceti_full:
        return GuildCall(mag_id, "Aceticlastic methanogen", confidence_tier="confirmed")
    if has_meoh_likely or has_methylamine_likely:
        ct = "confirmed" if has_methyl_class_full else "likely"
        return GuildCall(mag_id, "Methylotrophic methanogen", confidence_tier=ct)
    if has_h2_likely or has_aceti_likely:
        ct = "confirmed" if has_h2_full else "likely"
        return GuildCall(mag_id, "Hydrogenotrophic methanogen", confidence_tier=ct)

    srb_conf = calls["sulfate_reduction"].confidence
    if srb_conf >= 2:
        ct = "confirmed" if srb_conf == 3 else "likely"
        return GuildCall(mag_id, "Sulfate/sulfur respirer", confidence_tier=ct)

    # Syntrophic butyrate oxidiser (Supplementary Methods 5): hbd, crt and bcd with etfAB, without buk, ptb or atoDA,
    # after the methanogen and sulfate-reducer tests and before the homoacetogen test. crt is K01715.
    if (all(ev.has_ko(k) for k in ("K00074", "K01715", "K00248", "K03521", "K03522"))
            and not any(ev.has_ko(k) for k in ("K00929", "K00634", "K01034", "K01035"))):
        return GuildCall(mag_id, "Syntrophic butyrate oxidiser", confidence_tier="likely")

    if calls["homoacetogenesis_WLP"].confidence >= 2 or calls["methanol_oxidation_bacterial"].confidence >= 2:
        ct = "confirmed" if max(calls["homoacetogenesis_WLP"].confidence,
                                 calls["methanol_oxidation_bacterial"].confidence) == 3 else "likely"
        subg = "methanol-handling" if calls["methanol_oxidation_bacterial"].confidence >= 2 else ""
        return GuildCall(mag_id, "Homoacetogen", subguild=subg, confidence_tier=ct)

    n_polysac = sum(1 for f, n in ev.cazyme.items() if n > 0 and (f.startswith("GH") or f.startswith("PL") or f.startswith("CE")))
    n_merops = sum(ev.merops.values())
    opp_nik = any(ev.has_ko(k) for k in PEPTIDE_ABC)

    if n_merops >= 30 and (opp_nik or n_polysac < 8):
        ct = "confirmed" if (opp_nik and n_merops >= 50) else "likely"
        return GuildCall(mag_id, "AA/peptide fermenter", confidence_tier=ct)
    if n_polysac >= 15:
        ct = "confirmed" if n_polysac >= 20 else "likely"
        return GuildCall(mag_id, "Saccharolytic fermenter", confidence_tier=ct)
    if n_polysac >= 5 and n_merops >= 15:
        ct = "confirmed" if (n_polysac >= 10 and n_merops >= 30) else "likely"
        return GuildCall(mag_id, "Mixed fermenter", confidence_tier=ct)
    if n_polysac >= 5:
        return GuildCall(mag_id, "Saccharolytic fermenter", confidence_tier="likely")
    if n_merops >= 15:
        return GuildCall(mag_id, "AA/peptide fermenter", confidence_tier="likely")
    if calls["fermentation_glycolytic"].confidence >= 1 or n_polysac > 0 or n_merops > 0:
        return GuildCall(mag_id, "Mixed fermenter", confidence_tier="low_conf")
    return inheritance_fallback(mag_id, ev)

def inheritance_fallback(mag_id: str, ev: MagEvidence) -> GuildCall:
    if ev.tier == "recruitment_only_<50" or ev.classification.startswith("Unclassified") or not ev.classification:
        return GuildCall(mag_id, "unclassified_low_completeness", confidence_tier="low_conf",
                         inheritance_used=True, inheritance_level="tier_3_or_unclassified")
    return GuildCall(mag_id, "unresolved", confidence_tier="low_conf",
                     inheritance_used=True, inheritance_level="taxonomy_present_but_no_match")

def write_pathway_matrix(calls_per_mag: dict[str, dict[str, PathwayCall]], pathways: list[str], out: Path) -> None:
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", encoding="utf-8") as f:
        f.write("mag_id\t" + "\t".join(pathways) + "\n")
        for mag in sorted(calls_per_mag):
            row = [mag] + [str(calls_per_mag[mag][p].confidence) for p in pathways]
            f.write("\t".join(row) + "\n")

def write_pathway_long(calls_per_mag: dict[str, dict[str, PathwayCall]], out: Path) -> None:
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", encoding="utf-8") as f:
        f.write("mag_id\tpathway\tconfidence\tmodule_id\tmodule_kos_present\t"
                "module_kos_total\tmodule_completeness\treasons\tsuppressions\n")
        for mag in sorted(calls_per_mag):
            for pw_name, pc in calls_per_mag[mag].items():
                completeness = f"{pc.module_completeness:.3f}" if pc.module_kos_total else ""
                reasons = " | ".join(pc.reasons) if pc.reasons else ""
                suppressions = " | ".join(pc.suppressions) if pc.suppressions else ""
                f.write(f"{mag}\t{pc.pathway}\t{pc.confidence}\t{pc.module_id}\t"
                        f"{pc.module_kos_present}\t{pc.module_kos_total}\t{completeness}\t"
                        f"{reasons}\t{suppressions}\n")

def comp_tier(c: float) -> str:
    if c >= 90: return "HQ"
    if c >= 80: return "near_complete"
    if c >= 50: return "red_flag_50_80"
    return "fragment"

def write_guild_calls(guilds: dict[str, GuildCall], evidence: dict[str, MagEvidence], out: Path) -> None:
    with out.open("w", encoding="utf-8") as f:
        f.write("mag_id\tdisplay_name\tcompleteness\tcompleteness_tier\tcompleteness_flag\tguild\tsubguild\tconfidence_tier\tinheritance_used\tinheritance_level\tn_polysac_cazyme\tn_merops_total\n")
        for mag in sorted(guilds):
            g = guilds[mag]
            ev = evidence[mag]
            comp = ev.completeness
            tier = comp_tier(comp)
            flag = "" if tier in ("HQ","near_complete") else f"low_completeness_{tier}"
            display = getattr(ev, "display_name", "") or _fallback_display(getattr(ev, "classification", ""))
            f.write(f"{mag}\t{display}\t{comp:.2f}\t{tier}\t{flag}\t"
                    f"{g.guild}\t{g.subguild}\t{g.confidence_tier}\t"
                    f"{str(g.inheritance_used).lower()}\t{g.inheritance_level}\t"
                    f"{len(polysac_families(ev))}\t{sum(ev.merops.values())}\n")

def _fallback_display(class_str: str) -> str:
    if not class_str or class_str.lower().startswith("unclassified"):
        return class_str.strip() or "Unclassified"
    for p in reversed(class_str.split(";")):
        p = p.strip()
        if "__" in p:
            _, val = p.split("__", 1)
            if val.strip():
                return val.strip()
    return class_str.strip()

def write_trace(mag: str, ev: MagEvidence, calls: dict[str, PathwayCall], guild: GuildCall, out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    p = out_dir / f"{mag}.md"
    with p.open("w", encoding="utf-8") as f:
        f.write(f"# Cascade trace — `{mag}`\n\n")
        f.write(f"**Classification:** {ev.classification or '—'}\n")
        f.write(f"**Tier:** {ev.tier or '—'}\n")
        f.write(f"**Completeness/Contamination:** {ev.completeness:.1f} / {ev.contamination:.1f}\n\n")
        f.write(f"**Guild call:** `{guild.guild}`")
        if guild.subguild:
            f.write(f" / `{guild.subguild}`")
        f.write(f" ({guild.confidence_tier})\n")
        if guild.inheritance_used:
            f.write(f"  *(inheritance used: {guild.inheritance_level})*\n")
        f.write("\n## Pathway-by-pathway\n\n")
        for pw, pc in calls.items():
            f.write(f"### {pw} — confidence {pc.confidence}\n")
            for r in pc.reasons:
                f.write(f"  - reason: {r}\n")
            for s in pc.suppressions:
                f.write(f"  - suppression: {s}\n")
            f.write("\n")
        f.write("## Evidence summary\n")
        f.write(f"- KOs hit: {len(ev.kos)}; total ORF→KO: {sum(ev.kos.values())}\n")
        f.write(f"- Custom HMMs hit: {sorted(ev.custom_hmms)}\n")
        f.write(f"- HydDB hits: {len(ev.hyddb)}; classes: {sorted(ev.hyddb_classes())}\n")
        f.write(f"- MEROPS families: {len(ev.merops)}; total hits: {sum(ev.merops.values())}\n")
        f.write(f"- CAZyme families: {len(ev.cazyme)}; total hits: {sum(ev.cazyme.values())}\n")

def main(argv):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ko-matrix", default=str(KO_MATRIX))
    ap.add_argument("--panel-hits", default=str(PANEL_HITS))
    ap.add_argument("--methyl-hmm-dir", default=str(METHYL_HMM_DIR), help="folder of mtaC_hits.tbl and MT-II_bacterial_hits.tbl")
    ap.add_argument("--kofam-full", nargs="+", default=[str(KO_FULL), str(ADDED_KOFAM)],
                    help="KofamScan detail tables read for near-threshold Wood-Ljungdahl hits")
    ap.add_argument("--genomes", default=str(GENOMES), help="curated MAG FASTA files; hits on other contigs are not counted")
    ap.add_argument("--hyddb", default=str(HYDDB))
    ap.add_argument("--merops", default=str(MEROPS_HITS))
    ap.add_argument("--dbcan-dir", default=str(DBCAN_DIR))
    ap.add_argument("--metadata", default=str(META))
    ap.add_argument("--rules", default=str(FP_RULES))
    ap.add_argument("--out-dir", default=str(OUT_DIR))
    args = ap.parse_args(argv)

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    print(f"[cascade] loading metadata from {args.metadata}", file=sys.stderr)
    ev_by_mag = load_metadata(Path(args.metadata))
    print(f"[cascade] {len(ev_by_mag)} MAGs in metadata", file=sys.stderr)

    print(f"[cascade] loading KO matrix from {args.ko_matrix}", file=sys.stderr)
    load_ko_matrix(Path(args.ko_matrix), ev_by_mag)

    keep = load_curated_contigs(Path(args.genomes))
    load_wlp_near_threshold([Path(p) for p in args.kofam_full], keep, ev_by_mag)

    print(f"[cascade] loading custom HMM panel", file=sys.stderr)
    load_custom_hmms(Path(args.panel_hits), Path(args.methyl_hmm_dir), keep, ev_by_mag)

    print(f"[cascade] loading HydDB / MEROPS / CAZyme sidecars", file=sys.stderr)
    load_hyddb(Path(args.hyddb), keep, ev_by_mag)
    load_merops(Path(args.merops), keep, ev_by_mag)
    load_dbcan(Path(args.dbcan_dir), keep, ev_by_mag)

    print(f"[cascade] parsing false_positives rules", file=sys.stderr)
    fp = parse_false_positives(Path(args.rules))

    print(f"[cascade] scoring pathways for {len(ev_by_mag)} MAGs", file=sys.stderr)
    calls_per_mag: dict[str, dict[str, PathwayCall]] = {}
    guilds: dict[str, GuildCall] = {}
    for mag, ev in ev_by_mag.items():
        calls = {sc.__name__.replace("score_", ""): sc(ev, fp) for sc in PATHWAY_SCORERS}
        canonical = {pc.pathway: pc for pc in calls.values()}
        calls_per_mag[mag] = canonical
        guilds[mag] = collapse_to_guild(mag, canonical, ev)

    pathways = sorted({pc.pathway for sub in calls_per_mag.values() for pc in sub.values()})
    print(f"[cascade] writing pathway_confidence ({len(ev_by_mag)} × {len(pathways)})", file=sys.stderr)
    write_pathway_matrix(calls_per_mag, pathways, Path(args.out_dir) / "pathway_confidence_v5.tsv")

    print(f"[cascade] writing pathway_long with KEGG module completeness", file=sys.stderr)
    write_pathway_long(calls_per_mag, Path(args.out_dir) / "pathway_long_v5.tsv")

    print(f"[cascade] writing guild_calls", file=sys.stderr)
    write_guild_calls(guilds, ev_by_mag, Path(args.out_dir) / "guild_calls_v5.tsv")

    print(f"[cascade] writing per-MAG traces", file=sys.stderr)
    trace_dir = Path(args.out_dir) / "cascade_traces"
    for mag, calls in calls_per_mag.items():
        write_trace(mag, ev_by_mag[mag], calls, guilds[mag], trace_dir)

    counter = Counter(g.guild for g in guilds.values())
    print(f"\n[cascade] guild distribution:", file=sys.stderr)
    for guild, n in counter.most_common():
        print(f"  {guild}: {n}", file=sys.stderr)

if __name__ == "__main__":
    main(sys.argv[1:])
