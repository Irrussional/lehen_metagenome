"""Gibbs energies of H2-consuming processes over pH, H2 partial pressure and temperature (Figure 6).

Theory only: no measured value enters the grid. Output: phase_grid.tsv, measured_points.tsv and
term_audit.txt in OUT_DIR (default: this folder).

TERM 1  Standard Gibbs energy of reaction at 298.15 K from Gibbs energies of formation (Thauer, Jungermann
        and Decker 1977, Bacteriol Rev 41:100-180, Table 15). Gas values for species entering as a partial
        pressure; protons are carried explicitly in TERM 3.
TERM 2  Temperature correction, Gibbs-Helmholtz with enthalpies of formation from Wagman et al. 1982
        (J Phys Chem Ref Data 11 Suppl 2): dG(T) = dH(298) - T (dH(298) - dG(298)) / 298.15, assuming
        dCp = 0 over 298 to 328 K.
TERM 3  Reaction quotient, RT ln Q: gases as partial pressure in bar, solutes as molarity, protons at the
        stated pH, water activity 1.
TERM 4  Carrier midpoint potentials with their own proton stoichiometry. NAD+/NADH and NADP+/NADPH take one
        proton per two electrons (-31.1 mV per pH unit at 313 K); ferredoxin takes none. Midpoints at pH 7,
        298 K: NAD+/NADH -320 mV, NADP+/NADPH -324 mV (Thauer et al. 1977); ferredoxin -400 to -420 mV
        standard, -450 to -500 mV in vivo (Buckel and Thauer 2013, BBA 1827:94).
TERM 5  Ion-motive force for a membrane-bound ion-translocating hydrogenase run in the uptake direction: ions
        move inward down the electrochemical gradient, so the term is -n F |dp|, a gain. dp = dPsi -
        (2.303 RT / F) dpH_mem; dPsi -120 mV and dpH_mem 1.0 give about -182 mV at 313 K.
TERM 6  Activity coefficients by the Davies equation at an ionic strength of 0.3 mol/L, A = 0.5295 at 313 K.
TERM 7  Temperature coefficient of the carrier midpoints: not applied; 1 mV/K over 15 K would move each
        carrier reduction by 2.9 kJ per mol H2 (printed as a band).
TERM 8  Gas-phase non-ideality: fugacity coefficients at 313 K and about 50 bar, printed, not applied.
"""
import math
import os

R = 8.314462618e-3      # kJ / mol / K
F = 96.485              # kJ / (mol V)
T0 = 298.15
LN10 = math.log(10)

OUT = os.environ.get("OUT_DIR", os.path.dirname(os.path.abspath(__file__)))
os.makedirs(OUT, exist_ok=True)

# --- TERM 1 and TERM 2: formation data, kJ/mol. (dGf0 at 298.15 K, dHf0 at 298.15 K) -------------
# Thauer et al. 1977 Table 15 for dGf0; Wagman et al. 1982 for dHf0. Charge carried for TERM 6.
FORM = {
    "H2(g)":      (0.0, 0.0, 0),
    "H+":         (0.0, 0.0, 1),
    "H2O(l)":     (-237.178, -285.830, 0),
    "CO2(g)":     (-394.359, -393.509, 0),
    "CH4(g)":     (-50.75, -74.81, 0),
    "acetate-":   (-369.41, -486.01, -1),
    "NH4+":       (-79.37, -132.51, 1),
    # glycine zwitterion: the dGf0 that reproduces Schink 1997's -78 kJ for glycine + H2, as used in
    # Supplementary Note 2 of the manuscript; dHf0 from the crystal value plus enthalpy of solution.
    "glycine(aq)": (-370.8, -514.3, 0),
    "methanol(aq)": (-175.39, -245.931, 0),   # dGf0 Thauer 1977 Table 15; dHf0 Wagman 1982 (CH3OH ao)
    "HS-":        (12.05, -17.6, -1),
    # Sulfate: dGf0 and dHf0 NOT read at source for this project. The reaction is therefore built from
    # the tabulated dG0' of -151.9 kJ per mol sulfate at pH 7 and 298 K (Thauer et al. 1977, as given
    # in the secondary compilations) and its enthalpy is treated as unknown; see SULFATE_NOTE.
    "SO4--":      (None, None, -2),
}

SULFATE_DG0_PRIME_PH7 = -151.9   # kJ per mol sulfate, pH 7, 298.15 K
SULFATE_NOTE = ("Sulfate reduction is anchored on the tabulated dG0' of -151.9 kJ per mol sulfate at "
                "pH 7 and 298 K and is not temperature-corrected, its reaction enthalpy not having "
                "been read at source. Its 313 K row therefore carries an unquantified error of the "
                "order of several kJ and must not be ranked against the others to within 10 kJ.")


def dG0_T(species_stoich, T):
    """TERM 1 + TERM 2. dG0 of reaction at T, kJ per mol reaction as written."""
    dG, dH = 0.0, 0.0
    for sp, nu in species_stoich.items():
        g, h, _ = FORM[sp]
        dG += nu * g
        dH += nu * h
    dS = (dH - dG) / T0
    return dH - T * dS


def davies_gamma(z, I, T):
    """TERM 6. log10 activity coefficient, Davies equation."""
    if z == 0:
        return 0.0
    A = 0.5295                                   # Debye-Huckel A for water at 313 K, (mol/L)^-0.5
    return -A * z * z * (math.sqrt(I) / (1 + math.sqrt(I)) - 0.3 * I)


def E_H2(pH2, pH, T):
    """Potential of the 2H+/H2 couple, V. Protons at pH, H2 at pH2 bar."""
    return -(R * T / F) * LN10 * pH - (R * T / (2 * F)) * math.log(pH2)


def E_carrier(E7_298, h_per_2e, pH, T):
    """TERM 4. Carrier midpoint at the stated pH and T. h_per_2e protons per two electrons.
    No temperature coefficient is applied to the pH-7 value itself (TERM 7)."""
    return E7_298 - (h_per_2e / 2) * (R * T / F) * LN10 * (pH - 7)


# --- the processes, all expressed per mol H2 consumed ---------------------------------------------
CARRIERS = {
    "Ferredoxin, -420 mV":  (-0.420, 0.0),
    "Ferredoxin, -500 mV":  (-0.500, 0.0),
    "NAD+, -320 mV":        (-0.320, 1.0),
    "NADP+, -324 mV":       (-0.324, 1.0),
}

# balanced equations, per mol H2
RXN = {
    "Methanogenesis, CO2":   {"H2(g)": -1, "CO2(g)": -0.25, "CH4(g)": 0.25, "H2O(l)": 0.5},
    "Homoacetogenesis":      {"H2(g)": -1, "CO2(g)": -0.5, "acetate-": 0.25, "H+": 0.25,
                              "H2O(l)": 0.5},
    "Glycine reduction":     {"H2(g)": -1, "glycine(aq)": -1, "acetate-": 1, "NH4+": 1},
    # Hydrogen-dependent methylotrophic methanogenesis, CH3OH + H2 -> CH4 + H2O. One H2 per methanol,
    # so the per-mol-H2 basis is the reaction itself. The methanol-disproportionating route
    # (4 CH3OH -> 3 CH4 + CO2 + 2 H2O) and the aceticlastic route consume no H2 and cannot be placed
    # on these axes.
    "Methanol with H2":      {"H2(g)": -1, "methanol(aq)": -1, "CH4(g)": 1, "H2O(l)": 1},
}
# solute activities for TERM 3, mol/L. Theory: a single reference state, stated and held.
CONC = {"acetate-": 1e-3, "NH4+": 1e-3, "glycine(aq)": 1e-5, "HS-": 1e-4, "SO4--": 1e-3,
        "methanol(aq)": 1e-3}
I_STRENGTH = 0.3


def dG_reaction(name, pH2, pH, T, ideal=False):
    """TERM 1-3 (+6 unless ideal). kJ per mol H2."""
    st = RXN[name]
    g = dG0_T(st, T)
    for sp, nu in st.items():
        if sp == "H2(g)":
            a = pH2
        elif sp.endswith("(g)"):
            a = 1.0                      # CO2 held at 1 bar: a theoretical reference, stated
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
    """Sulfate reduction per mol H2, anchored on dG0' at pH 7 (see SULFATE_NOTE). Not T-corrected."""
    # SO4-- + 4 H2 + H+ -> HS- + 4 H2O, dG0'(pH 7) = -151.9 kJ per sulfate.
    # Remove the pH-7 proton convention, then re-apply the proton at the stated pH.
    g0 = SULFATE_DG0_PRIME_PH7 - R * T0 * LN10 * 7        # back out the pH-7 proton convention
    g = g0 + R * T * (math.log(CONC["HS-"]) - math.log(CONC["SO4--"])
                      - 4 * math.log(pH2) - LN10 * (-pH))
    return g / 4.0


def dG_carrier(cname, pH2, pH, T, n_ion=0.0, dp=-0.182):
    """TERM 4 (+5 where n_ion > 0). kJ per mol H2."""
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
    # produced-gas temperature at LESP-001A: 39.9 C near T1 and T2, record range 38.7 to 40.3 C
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

    # T1 and T2: pH and the H2 partial pressures of the productions nearest the samplings
    pts = [("T1", 0.65, 1.24, 7.68), ("T2", 3.99, 5.57, 6.57)]
    with open(os.path.join(OUT, "measured_points.tsv"), "w", encoding="utf-8") as fh:
        fh.write("point\tpH\tlog10_pH2_lo\tlog10_pH2_hi\n")
        for n, lo, hi, pH in pts:
            fh.write(f"{n}\t{pH}\t{math.log10(lo):.3f}\t{math.log10(hi):.3f}\n")

    # term audit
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

