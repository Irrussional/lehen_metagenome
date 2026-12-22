"""Gibbs energies of H2-consuming processes over pH, H2 partial pressure and temperature (Figure 6).

Output: phase_grid.tsv, measured_points.tsv and term_audit.txt in OUT_DIR (default: this folder).
Every process is calculated at the same reference activities (CONC) and per mol H2.

TERM 1  Standard Gibbs energy of reaction at 298.15 K, from Gibbs energies of formation (Thauer, Jungermann and
        Decker 1977, Bacteriol Rev 41:100-180, Table 15). Protons enter in TERM 3.
TERM 2  Temperature correction (Gibbs-Helmholtz) with enthalpies of formation from Wagman et al. 1982 (J Phys Chem
        Ref Data 11 Suppl 2): dG(T) = dH(298) - T (dH(298) - dG(298)) / 298.15, with dCp = 0 from 298 to 328 K.
TERM 3  RT ln Q, with gases as partial pressure in bar, solutes in mol/L, protons at the given pH and a water activity
        of 1.
TERM 4  Midpoint potentials of the carriers. NAD+ and NADP+ take up one proton per two electrons (-31.1 mV per pH unit
        at 313 K). The potential of ferredoxin is independent of pH. At pH 7 and 298 K: NAD+/NADH -320 mV, NADP+/NADPH -324 mV (Thauer et al.
        1977); ferredoxin -400 to -420 mV standard, -450 to -500 mV in vivo (Buckel and Thauer 2013, BBA 1827:94).
TERM 5  Ion-motive force for a membrane-bound hydrogenase in the direction of H2 uptake. Ions move inward along the
        electrochemical gradient, and the term is -n F |dp| with dp = dPsi - (2.303 RT / F) dpH_mem. A dPsi of -120 mV
        and a dpH_mem of 1.0 give about -182 mV at 313 K.
TERM 6  Activity coefficients (Davies equation) at an ionic strength of 0.3 mol/L, with A = 0.5295 at 313 K.
TERM 7  The midpoint potentials are used without a temperature coefficient. A coefficient of 1 mV/K over 15 K would
        change each carrier reduction by 2.9 kJ per mol H2.
TERM 8  Fugacity coefficients at 313 K and about 50 bar are printed for comparison. The grid uses partial pressures.
"""
import math
import os

R = 8.314462618e-3      # kJ / mol / K
F = 96.485              # kJ / (mol V)
T0 = 298.15
LN10 = math.log(10)

OUT = os.environ.get("OUT_DIR", os.path.dirname(os.path.abspath(__file__)))
os.makedirs(OUT, exist_ok=True)

# TERM 1 and TERM 2: (dGf0, dHf0, charge), kJ/mol at 298.15 K.
# dGf0 from Thauer et al. 1977 (Table 15), dHf0 from Wagman et al. 1982. The charge is used in TERM 6.
FORM = {
    "H2(g)":      (0.0, 0.0, 0),
    "H+":         (0.0, 0.0, 1),
    "H2O(l)":     (-237.178, -285.830, 0),
    "CO2(g)":     (-394.359, -393.509, 0),
    "CH4(g)":     (-50.75, -74.81, 0),
    "acetate-":   (-369.41, -486.01, -1),
    "NH4+":       (-79.37, -132.51, 1),
    # glycine zwitterion: dGf0 set to reproduce the -78 kJ of glycine + H2 in Schink 1997 (Supplementary Note 2),
    # dHf0 from the crystal and the enthalpy of solution
    "glycine(aq)": (-370.8, -514.3, 0),
    "methanol(aq)": (-175.39, -245.931, 0),   # dGf0 Thauer 1977 Table 15; dHf0 Wagman 1982 (CH3OH ao)
    "HS-":        (12.05, -17.6, -1),
    # Sulfate reduction is calculated from its dG0' of -151.9 kJ per mol sulfate at pH 7 and 298 K (Thauer et al. 1977,
    # taken from secondary compilations). Its enthalpy is treated as unknown (SULFATE_NOTE).
    "SO4--":      (None, None, -2),
}

SULFATE_DG0_PRIME_PH7 = -151.9   # kJ per mol sulfate, pH 7, 298.15 K
SULFATE_NOTE = ("Sulfate reduction is anchored on the tabulated dG0' of -151.9 kJ per mol sulfate at "
                "pH 7 and 298 K and is not temperature-corrected, its reaction enthalpy not having "
                "been read at source. Its 313 K row therefore carries an unquantified error of the "
                "order of several kJ and must not be ranked against the others to within 10 kJ.")


def dG0_T(species_stoich, T):
    """TERM 1 and TERM 2: standard Gibbs energy at T, kJ per mol of the reaction as written."""
    dG, dH = 0.0, 0.0
    for sp, nu in species_stoich.items():
        g, h, _ = FORM[sp]
        dG += nu * g
        dH += nu * h
    dS = (dH - dG) / T0
    return dH - T * dS


def davies_gamma(z, I, T):
    """TERM 6: log10 of the activity coefficient (Davies equation)."""
    if z == 0:
        return 0.0
    A = 0.5295                                   # Debye-Huckel constant of water at 313 K, (mol/L)^-0.5
    return -A * z * z * (math.sqrt(I) / (1 + math.sqrt(I)) - 0.3 * I)


def E_H2(pH2, pH, T):
    """Potential of the 2H+/H2 couple in V, pH2 in bar."""
    return -(R * T / F) * LN10 * pH - (R * T / (2 * F)) * math.log(pH2)


def E_carrier(E7_298, h_per_2e, pH, T):
    """TERM 4: potential of a carrier at the given pH and T, with h_per_2e protons per two electrons.
    E7_298 is used without a temperature coefficient (TERM 7)."""
    return E7_298 - (h_per_2e / 2) * (R * T / F) * LN10 * (pH - 7)


# potential at pH 7 in V, protons per two electrons
CARRIERS = {
    "Ferredoxin, -420 mV":  (-0.420, 0.0),
    "Ferredoxin, -500 mV":  (-0.500, 0.0),
    "NAD+, -320 mV":        (-0.320, 1.0),
    "NADP+, -324 mV":       (-0.324, 1.0),
}

# reactions per mol H2
RXN = {
    "Methanogenesis, CO2":   {"H2(g)": -1, "CO2(g)": -0.25, "CH4(g)": 0.25, "H2O(l)": 0.5},
    "Homoacetogenesis":      {"H2(g)": -1, "CO2(g)": -0.5, "acetate-": 0.25, "H+": 0.25,
                              "H2O(l)": 0.5},
    "Glycine reduction":     {"H2(g)": -1, "glycine(aq)": -1, "acetate-": 1, "NH4+": 1},
    # CH3OH + H2 -> CH4 + H2O. Methanol disproportionation (4 CH3OH -> 3 CH4 + CO2 + 2 H2O) and aceticlastic
    # methanogenesis consume no H2 and are left out.
    "Methanol with H2":      {"H2(g)": -1, "methanol(aq)": -1, "CH4(g)": 1, "H2O(l)": 1},
}
# reference activities for TERM 3, mol/L
CONC = {"acetate-": 1e-3, "NH4+": 1e-3, "glycine(aq)": 1e-5, "HS-": 1e-4, "SO4--": 1e-3,
        "methanol(aq)": 1e-3}
I_STRENGTH = 0.3


def dG_reaction(name, pH2, pH, T, ideal=False):
    """TERM 1 to TERM 3, and TERM 6 unless ideal, kJ per mol H2."""
    st = RXN[name]
    g = dG0_T(st, T)
    for sp, nu in st.items():
        if sp == "H2(g)":
            a = pH2
        elif sp.endswith("(g)"):
            a = 1.0                      # CO2 and CH4 at 1 bar
        elif sp == "H2O(l)":
            continue
        elif sp == "H+":
            a = 10 ** (-pH)
        else:
            a = CONC[sp]
        z = FORM[sp][2]
        lg = 0.0 if (ideal or sp == "H+") else davies_gamma(z, I_STRENGTH, T)
        g += nu * R * T * (math.log(a) + LN10 * lg)
    return g


def dG_sulfate(pH2, pH, T):
    """Sulfate reduction from its dG0' at pH 7 and 298 K (SULFATE_NOTE), kJ per mol H2."""
    # SO4-- + 4 H2 + H+ -> HS- + 4 H2O, -151.9 kJ per mol sulfate at pH 7. The proton term is taken out at pH 7 and
    # added at the given pH.
    g0 = SULFATE_DG0_PRIME_PH7 - R * T0 * LN10 * 7
    g = g0 + R * T * (math.log(CONC["HS-"]) - math.log(CONC["SO4--"])
                      - 4 * math.log(pH2) - LN10 * (-pH))
    return g / 4.0


def dG_carrier(cname, pH2, pH, T, n_ion=0.0, dp=-0.182):
    """TERM 4, and TERM 5 where n_ion > 0, kJ per mol H2."""
    E7, hpe = CARRIERS[cname]
    Ec = E_carrier(E7, hpe, pH, T)
    g = -2 * F * (Ec - E_H2(pH2, pH, T))
    return g - n_ion * F * abs(dp)


PROCESSES = [
    ("Ferredoxin, -420 mV", "carrier"),
    ("Ferredoxin, -500 mV", "carrier"),
    ("Ferredoxin, -420 mV, 1 ion", "carrier_ion"),
    ("Ferredoxin, -500 mV, 1 ion", "carrier_ion"),
    ("NAD+, -320 mV", "carrier"),
    ("Methanogenesis, CO2", "rxn"),
    ("Homoacetogenesis", "rxn"),
    ("Sulfate reduction", "sulfate"),
    ("Glycine reduction", "rxn"),
    ("Methanol with H2", "rxn"),
]


def value(label, pH2, pH, T):
    if label.endswith(", 1 ion"):
        return dG_carrier(label[:-len(", 1 ion")], pH2, pH, T, n_ion=1.0)
    if label in CARRIERS:
        return dG_carrier(label, pH2, pH, T)
    if label == "Sulfate reduction":
        return dG_sulfate(pH2, pH, T)
    return dG_reaction(label, pH2, pH, T)


def main():
    pHs = [5.5 + 0.025 * i for i in range(121)]            # 5.5 to 8.5
    lps = [-4.0 + 0.04 * i for i in range(126)]            # 1e-4 to 10 bar
    # temperature of the produced gas of LESP-001A: 39.9 C near T1 and T2, 38.7 to 40.3 C over the record
    temps = [(311.85, "38.7 C"), (313.05, "39.9 C"), (313.45, "40.3 C")]

    rows = ["process\ttemp\tpH\tlog10_pH2\tdG_per_H2"]
    for label, _ in PROCESSES:
        for T, tlab in temps:
            for pH in pHs:
                for lp in lps:
                    v = value(label, 10 ** lp, pH, T)
                    rows.append(f"{label}\t{tlab}\t{pH:.3f}\t{lp:.3f}\t{v:.4f}")
    with open(os.path.join(OUT, "phase_grid.tsv"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(rows) + "\n")

    # T1 and T2: pH, and H2 partial pressures of the gas productions nearest to the samplings
    pts = [("T1", 0.65, 1.24, 7.68), ("T2", 3.99, 5.57, 6.57)]
    with open(os.path.join(OUT, "measured_points.tsv"), "w", encoding="utf-8") as fh:
        fh.write("point\tpH\tlog10_pH2_lo\tlog10_pH2_hi\n")
        for n, lo, hi, pH in pts:
            fh.write(f"{n}\t{pH}\t{math.log10(lo):.3f}\t{math.log10(hi):.3f}\n")

    # values per process for term_audit.txt
    lines = [__doc__, "", "== Magnitudes at pH 6.57, 313.15 K, pH2 5.0 bar (kJ per mol H2) =="]
    for label, _ in PROCESSES:
        lines.append(f"  {label:32s} {value(label, 5.0, 6.57, 313.15):+8.2f}")
    lines.append("")
    lines.append("== pH dependence, kJ per mol H2 per pH unit, 313.15 K ==")
    for label, _ in PROCESSES:
        d = value(label, 5.0, 7.0, 313.15) - value(label, 5.0, 6.0, 313.15)
        lines.append(f"  {label:32s} {d:+8.2f}")
    lines.append("")
    lines.append("== TERM 6, Davies shift at I = 0.3 mol/L, 313 K (kJ per mol H2) ==")
    for label in RXN:
        d = dG_reaction(label, 5.0, 6.57, 313.15) - dG_reaction(label, 5.0, 6.57, 313.15, ideal=True)
        lines.append(f"  {label:32s} {d:+8.2f}")
    lines.append("")
    lines.append("== TERM 7 band, 1 mV/K over 15 K on a carrier midpoint ==")
    lines.append(f"  +/- {2 * F * 0.015:.2f} kJ per mol H2 on every carrier row.")
    lines.append("")
    lines.append("== TERM 8, fugacity at 50 bar total, 313 K, from the second virial coefficient ==")
    for sp, phi, nu in (("H2", 1.03, -1), ("CH4", 0.93, 0.25), ("CO2", 0.81, -0.25)):
        lines.append(f"  {sp:4s} phi {phi:4.2f}: {nu * R * 313.15 * math.log(phi):+6.2f}")
    lines.append("")
    lines.append("== TERM 5, ion-motive force band ==")
    for dp in (-0.150, -0.182, -0.200):
        lines.append(f"  dp {1000 * dp:.0f} mV: one ion supplies {F * abs(dp):.1f} kJ per mol H2 "
                     f"({F * abs(dp) / 70:.2f} ATP equivalent at 70 kJ per ATP, or 0.25 to 0.33 ATP "
                     f"spent at 3 to 4 ions per ATP).")
    lines.append("")
    lines.append(SULFATE_NOTE)
    with open(os.path.join(OUT, "term_audit.txt"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines[-40:]))
    print(f"\nwrote {OUT}")


if __name__ == "__main__":
    main()

