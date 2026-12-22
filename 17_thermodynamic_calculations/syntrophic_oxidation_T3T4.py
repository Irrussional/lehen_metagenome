import math, os
import pandas as pd

ROOT = os.environ.get("LEHEN_ROOT", ".")
LC = f"{ROOT}/1_AZA_new/3_Liquid_Chromatography_Graph_Pad/data.xlsx"
MW = {"acetate": 60.052, "butyrate": 88.106}
PKA = {"acetate": 4.76, "butyrate": 4.81}
out = []
p = lambda s: (print(s), out.append(s))

lc = pd.read_excel(LC).rename(columns={"Unnamed: 0": "date"}).dropna(subset=["date"]).set_index("date")

CAL = 4.184e-3
Gf = {"acetate": -369.41, "butyrate": -352.63, "H2O": -237.178, "CO2": -394.359, "H2": 0.0, "H+": 0.0}
Hf = {"acetate": -486.01, "butyrate": -128630 * CAL, "H2O": -285.830, "CO2": -393.509, "H2": 0.0, "H+": 0.0}
G_BUT_SHOCK = -84650 * CAL
T, T0, R = 313.15, 298.15, 8.314462618e-3
RT = R * T

SAO = {"acetate": -1, "H+": -1, "H2O": -2, "CO2": 2, "H2": 4}
SBO = {"butyrate": -1, "H2O": -2, "acetate": 2, "H+": 1, "H2": 2}

def std(st, gf=Gf):
    dG = sum(n * gf[s] for s, n in st.items())
    dH = sum(n * Hf[s] for s, n in st.items())
    return dG, dH, dH + (dG - dH) * T / T0

KH = 7.8e-6 * 1e5 / 1e3 * math.exp(530 * (1 / T - 1 / T0))
p(f"Henry constant of H2 at {T:.2f} K: {KH*1e3:.3f} mM per bar (298.15 K: {7.8e-4*1e3:.3f})")

g298a, h298a, g0a = std(SAO)
g298b, h298b, g0b = std(SBO)
p(f"Acetate oxidation   CH3COO- + H+ + 2 H2O -> 2 CO2 + 4 H2: dG0 298 K {g298a:.1f}, dH0 {h298a:.1f}, "
  f"dG0 313 K {g0a:.1f} kJ/mol (pH 0)")
p(f"Butyrate oxidation  C3H7COO- + 2 H2O -> 2 CH3COO- + H+ + 2 H2: dG0 298 K {g298b:.1f} (pH 7: "
  f"{g298b - R*T0*math.log(10)*7:.1f}), dH0 {h298b:.1f}, dG0 313 K {g0b:.1f} kJ/mol (pH 0)")
assert (round(g298a, 1), round(g0a, 1)) == (55.0, 44.2), "SAO standard values differ from electron_budget.py"

wd = {"T3 (12-14 Oct 2023)": (24040, 816, 246, 61, 32, 2.38, "Oct-23"),
      "T4 (7 Feb 2024)": (3792, 196, 1, 46, 34, 4.65, "Mar-24")}
check = {"T3 (12-14 Oct 2023)": (85, 99, 20.8), "T4 (7 Feb 2024)": (80, 85, 73.4)}
ion = lambda tot, a, pH: tot / (1 + 10 ** (PKA[a] - pH))
for name, (ch4, h2, co2, pst, pend, fin, date) in wd.items():
    tot = ch4 + h2 + co2
    mean_h2, co2s = h2 / tot, co2 / tot
    pH2 = (min(mean_h2, fin / 100) * pend, max(mean_h2, fin / 100) * pst)
    pCO2 = (co2s * pend, co2s * pst)
    pH = lc.at[date, "pH"]
    Hp = 10 ** -pH
    ac_t = lc.at[date, "acetate"] / MW["acetate"]
    bu_t = lc.at[date, "butyrate"] / MW["butyrate"]
    ac, bu = ion(ac_t, "acetate", pH), ion(bu_t, "butyrate", pH)
    p("")
    p(f"{name}: pH {pH:.2f}; acetate {ac_t*1e3:.1f} mM ({ac*1e3:.1f} mM anion), butyrate {bu_t*1e3:.1f} mM "
      f"({bu*1e3:.1f} mM anion); pH2 {pH2[0]:.2f} to {pH2[1]:.2f} bar, pCO2 {pCO2[0]:.3f} to {pCO2[1]:.3f} bar")
    p(f"  dissolved H2 at the measured pH2: {KH*pH2[0]*1e3:.2f} to {KH*pH2[1]*1e3:.2f} mM")
    ga = [g0a + RT * math.log(pc ** 2 * ph ** 4 / (ac * Hp)) for ph, pc in zip(pH2, pCO2)]
    ta = [math.exp((-g0a - RT * math.log(pc ** 2 / (ac * Hp))) / (4 * RT)) * 1e5 for pc in pCO2]
    lo, hi, thr = check[name]
    assert (round(min(ga)), round(max(ga)), round(ta[0], 1)) == (lo, hi, thr), f"SAO check failed at {name}"
    p(f"  Acetate oxidation: dG {min(ga):+.1f} to {max(ga):+.1f} kJ/mol (matches Supplementary Note 2); "
      f"exergonic below {ta[0]:.1f} Pa H2 (low case, pCO2 {pCO2[0]:.3f} bar) and {ta[1]:.1f} Pa (high case, "
      f"pCO2 {pCO2[1]:.3f} bar)")
    p(f"    dissolved H2 at threshold: {KH*ta[0]*1e-5*1e9:.0f} nM (low case), {KH*ta[1]*1e-5*1e9:.0f} nM (high case)")
    p(f"    measured / threshold: {pH2[0]*1e5/ta[0]:,.0f}x (low case) to {pH2[1]*1e5/ta[1]:,.0f}x (high case)")
    gb = [g0b + RT * math.log(ac ** 2 * Hp * ph ** 2 / bu) for ph in pH2]
    tb = math.exp((-g0b - RT * math.log(ac ** 2 * Hp / bu)) / (2 * RT)) * 1e5
    p(f"  Butyrate oxidation: dG {gb[0]:+.1f} to {gb[1]:+.1f} kJ/mol; exergonic below {tb:.0f} Pa H2 "
      f"({tb*1e-5*1e3:.2g} mbar; no CO2 term)")
    p(f"    dissolved H2 at threshold: {KH*tb*1e-5*1e6:.2f} uM")
    p(f"    measured / threshold: {pH2[0]*1e5/tb:,.0f}x to {pH2[1]*1e5/tb:,.0f}x")
    acz = [math.sqrt(bu * math.exp(-g0b / RT) / (Hp * ph ** 2)) * (1 + 10 ** (PKA["acetate"] - pH)) for ph in pH2]
    p(f"    total acetate at which dG = 0 at the measured pH2: {acz[1]*1e6:.0f} to {acz[0]*1e6:.0f} uM "
      f"(measured {ac_t*1e3:.1f} mM)")
    g0s = std(SBO, {**Gf, "butyrate": G_BUT_SHOCK})[2]
    tb_s = tb * math.exp(-(g0s - g0b) / (2 * RT))
    p(f"    sensitivity, butyrate dGf of Shock 1995 ({G_BUT_SHOCK:.2f} instead of {Gf['butyrate']:.2f} kJ/mol): "
      f"dG {g0s - g0b:+.2f} kJ/mol, threshold {tb_s:.0f} Pa")

p("")
p("Thresholds are for dG = 0; a cell needs a negative dG, which would lower each threshold further.")

open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "syntrophic_oxidation_T3T4_output.txt"), "w").write(
    "\n".join(out) + "\n")
