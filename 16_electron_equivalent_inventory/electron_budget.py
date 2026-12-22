import math, os
import pandas as pd

ROOT = os.environ.get("LEHEN_ROOT", ".")
LC = f"{ROOT}/1_AZA_new/3_Liquid_Chromatography_Graph_Pad/data.xlsx"
MW = {"methanol": 32.042, "acetate": 60.052, "ethanol": 46.069, "butyrate": 88.106, "iso-butyrate": 88.106}
EQ = {"methanol": 6, "acetate": 8, "ethanol": 12, "butyrate": 20, "iso-butyrate": 20}
PRODUCTS = ("acetate", "ethanol", "butyrate", "iso-butyrate")
out = []
p = lambda s: (print(s), out.append(s))

lc = pd.read_excel(LC).rename(columns={"Unnamed: 0": "date"}).dropna(subset=["date"]).set_index("date")
lc = lc.drop(index="Apr-25")

def meq(date, a):
    v = lc.at[date, a]
    return 0.0 if pd.isna(v) else v / MW[a] * 1000 * EQ[a]

def products(date, ethanol_gL=None):
    tot = 0.0
    for a in PRODUCTS:
        if a == "ethanol" and ethanol_gL is not None:
            tot += ethanol_gL / MW[a] * 1000 * EQ[a]
        else:
            tot += meq(date, a)
    return tot

M2 = meq("Jul-20", "methanol")
P2, P4 = products("Jul-20"), products("Mar-24")
D = 1.29   # 1 + 10/35: the water level increased by 10 m on a column of 35 m, complete mixing assumed
p(f"Methanol at T2: {lc.at['Jul-20','methanol']/MW['methanol']*1000:.1f} mM = {M2:.0f} meq/L")
p(f"Products at T2 {P2:.1f} meq/L; at T4 {P4:.1f} meq/L (" + ", ".join(f"{a} {meq('Mar-24', a):.1f}" for a in PRODUCTS) + ")")
p(f"Dilution bound D = {D:.3f}")
s1 = (P4 - P2) / M2; s2 = (D * P4 - P2) / M2
biomass_C = 2.8 * 0.44 / 12.011
biomass_e = biomass_C * 4.2 / EQ["methanol"]
p(f"Soluble share of methanol electrons at T4: {s1*100:.1f} % (D = 1), {s2*100:.1f} % (D = {D:.2f})")
p(f"Biomass: at most {biomass_C*100:.1f} % of methanol carbon, {biomass_e*100:.1f} % of its electrons")
p(f"Residual (left the dissolved pool): at least {(1-s1-biomass_e)*100:.1f} % (D = 1), {(1-s2-biomass_e)*100:.1f} % (D)")

ETOH_OCT22 = float(lc.at["Oct-22", "ethanol"])
gain = products("Oct-22", ETOH_OCT22) - P2
Mcons = M2 - meq("Oct-22", "methanol")
p(f"October 2022: products {gain:.0f} meq/L above T2 = {gain/M2*100:.1f} % of T2 methanol electrons, "
  f"{gain/Mcons*100:.1f} % of the {Mcons:.0f} meq/L of methanol consumed by then; methanol remaining "
  f"{meq('Oct-22','methanol'):.0f} meq/L")

dM = meq("Mar-22", "methanol") - meq("Oct-22", "methanol")
gain_mo = products("Oct-22", ETOH_OCT22) - products("Mar-22")
p(f"March to October 2022: products gained {gain_mo:.0f} meq/L against {dM:.0f} meq/L released by methanol consumed "
  f"({gain_mo/dM*100:.1f} %)")

gainD = D * products("Oct-22", ETOH_OCT22) - P2
McD = M2 - D * meq("Oct-22", "methanol")
p(f"October 2022 at D = {D:.2f}: products {gainD:.0f} meq/L above T2 = {gainD/McD*100:.1f} % of the {McD:.0f} meq/L "
  f"of methanol consumed by then (D from the water level)")

Gf = {"acetate": -369.41, "H2O": -237.178, "CO2": -394.359, "H2": 0.0, "H+": 0.0}
Hf = {"acetate": -486.01, "H2O": -285.830, "CO2": -393.509, "H2": 0.0, "H+": 0.0}
T, R = 313.15, 8.314462618e-3
dG298 = 2 * Gf["CO2"] + 4 * Gf["H2"] - Gf["acetate"] - Gf["H+"] - 2 * Gf["H2O"]
dH298 = 2 * Hf["CO2"] + 4 * Hf["H2"] - Hf["acetate"] - Hf["H+"] - 2 * Hf["H2O"]
dG0 = dH298 + (dG298 - dH298) * T / 298.15
p(f"Acetate oxidation: dG0 298 K {dG298:.1f}, 313 K (pH 0) {dG0:.1f} kJ/mol")
wd = {"T3 (12-14 Oct 2023)": (24040, 816, 246, 61, 32, 2.38, "Oct-23"),
      "T4 (7 Feb 2024)": (3792, 196, 1, 46, 34, 4.65, "Mar-24")}
for name, (ch4, h2, co2, pst, pend, fin, date) in wd.items():
    tot = ch4 + h2 + co2
    mean_h2, co2s = h2 / tot, co2 / tot
    pH2 = (min(mean_h2, fin / 100) * pend, max(mean_h2, fin / 100) * pst)
    pCO2 = (co2s * pend, co2s * pst)
    ac = lc.at[date, "acetate"] / MW["acetate"]
    pH = lc.at[date, "pH"]
    ion = ac / (1 + 10 ** (4.76 - pH))
    g = [dG0 + R * T * math.log(pc ** 2 * ph ** 4 / (ion * 10 ** -pH)) for ph, pc in zip(pH2, pCO2)]
    p(f"{name}: pH2 {pH2[0]:.2f}-{pH2[1]:.2f} bar, pCO2 {pCO2[0]:.3f}-{pCO2[1]:.3f} bar, acetate {ac*1000:.1f} mM, "
      f"pH {pH:.2f}: dG {min(g):+.0f} to {max(g):+.0f} kJ/mol; exergonic only below "
      f"{math.exp((-dG0 - R*T*math.log(pCO2[0]**2/(ion*10**-pH)))/(4*R*T))*1e5:.1f} Pa H2 at the low CO2")

open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "electron_budget_output.txt"), "w").write("\n".join(out) + "\n")
