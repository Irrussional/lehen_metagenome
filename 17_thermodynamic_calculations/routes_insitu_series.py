import math, json, os, datetime as dt

Gf = {'MeOH': -175.39, 'CH4': -50.75, 'CO2': -394.359, 'H2O': -237.178, 'H2': 0.0, 'Ac': -369.41, 'H': 0.0}
Hf = {'MeOH': -245.931, 'CH4': -74.81, 'CO2': -393.509, 'H2O': -285.830, 'H2': 0.0, 'Ac': -486.01, 'H': 0.0}
R, T0, T = 8.314e-3, 298.15, 313.15
RT = R * T

RXN = {
 'R0 hydrogenotrophic methanogenesis':          {'H2': -4, 'CO2': -1, 'CH4': 1, 'H2O': 2},
 'Eq.1 methanol disproportionation':             {'MeOH': -4, 'CH4': 3, 'CO2': 1, 'H2O': 2},
 'Eq.2 H2-dependent methyl reduction':           {'MeOH': -1, 'H2': -1, 'CH4': 1, 'H2O': 1},
 'Eq.3 mixotrophic acetogenesis':                {'MeOH': -1, 'CO2': -3, 'H2': -5, 'Ac': 2, 'H': 2, 'H2O': 3},
 'Eq.4 methanol disproportionation to acetate':  {'MeOH': -4, 'CO2': -2, 'Ac': 3, 'H': 3, 'H2O': 2},
 'R5 acetogenesis from H2 and CO2':              {'H2': -4, 'CO2': -2, 'Ac': 1, 'H': 1, 'H2O': 2},
 'R6 aceticlastic methanogenesis':               {'Ac': -1, 'H': -1, 'CH4': 1, 'CO2': 1},
}
DIV = {k: (-v.get('MeOH', 0), -v.get('H2', 0), v.get('CH4', 0) or v.get('Ac', 0)) for k, v in RXN.items()}

def std(st):
    dG = sum(n * Gf[s] for s, n in st.items()); dH = sum(n * Hf[s] for s, n in st.items())
    return dH - T * (dH - dG) / T0

def std_pH7(st):
    return std(st) + st.get('H', 0) * RT * math.log(1e-7)

def insitu(st, pH2, pCH4, pCO2, meoh, ac, pH):
    act = {'H2': pH2, 'CH4': pCH4, 'CO2': pCO2, 'MeOH': meoh, 'Ac': ac, 'H': 10 ** (-pH), 'H2O': 1.0}
    return std(st) + RT * sum(n * math.log(act[s]) for s, n in st.items())

def gas_case(ch4, h2, co2, p_start, p_end, final_h2_pct):
    tot = ch4 + h2 + co2
    fH2m, fCO2, fCH4 = h2 / tot, co2 / tot, ch4 / tot
    fH2f = final_h2_pct / 100
    lo = dict(pH2=min(fH2m, fH2f) * p_end,   pCO2=fCO2 * p_end,   pCH4=fCH4 * p_end)
    hi = dict(pH2=max(fH2m, fH2f) * p_start, pCO2=fCO2 * p_start, pCH4=fCH4 * p_start)
    return lo, hi

def merge(cases):
    lo = {k: min(c[0][k] for c in cases) for k in ('pH2', 'pCO2', 'pCH4')}
    hi = {k: max(c[1][k] for c in cases) for k in ('pH2', 'pCO2', 'pCH4')}
    return lo, hi

T2_lo = dict(pH2=3.99, pCH4=28.4, pCO2=0.65)
T2_hi = dict(pH2=5.57, pCH4=39.5, pCO2=0.90)

PERIODS = {
 'October 2022':     [(18362, 621, 102, 57.7, 42.0, 3.74), (14746, 1005, 16, 58.9, 37.4, 5.03)],
 'T3, October 2023': [(24040, 816, 246, 61.0, 32.0, 2.38)],
 'T4, March 2024':   [(3792, 196, 1, 46.0, 34.0, 4.65)],
 'April 2025':       [(17635, 1090, 93, 60.0, 34.0, 5.01)],
}
GAS = {k: merge([gas_case(*p) for p in v]) for k, v in PERIODS.items()}
GAS['T2, July 2020'] = (T2_lo, T2_hi)

import pandas as pd
_lc = pd.read_excel(os.path.join(os.environ.get('LEHEN_ROOT', '.'), '1_AZA_new/3_Liquid_Chromatography_Graph_Pad/data.xlsx')).rename(columns={'Unnamed: 0': 'date'}).dropna(subset=['date']).set_index('date')
_row = lambda d: (float(_lc.at[d, 'acetate']), float(_lc.at[d, 'pH']), float(_lc.at[d, 'methanol']))
LC = {'T2, July 2020': _row('Jul-20'), 'October 2022': _row('Oct-22'), 'T3, October 2023': _row('Oct-23'),
      'T4, March 2024': _row('Mar-24'), 'April 2025': _row('Apr-25')}
MEOH_T2 = LC['T2, July 2020'][2] / 32.042
PH_T2 = LC['T2, July 2020'][1]

def ac_ion(g_per_L, pH):
    c = g_per_L / 60.052
    return c / (1 + 10 ** (4.76 - pH))

out = {}
print("STANDARD STATE, 313 K: dG0 (pH 0) and dG0' (pH 7), kJ per reaction as written")
for k, st in RXN.items():
    print("  %-45s dG0 %8.1f   dG0' %8.1f   per mol CH4/acetate: %7.1f / %7.1f" % (k, std(st), std_pH7(st), std(st) / DIV[k][2], std_pH7(st) / DIV[k][2]))
    out[k] = dict(dG0=std(st), dG0p=std_pH7(st))

meoh, ac = MEOH_T2, ac_ion(*LC['T2, July 2020'][:2])
print("\nIN SITU AT T2 (%.0f mM methanol, acetate ion %.1f mM, pH %.2f; low / high gas case), kJ" % (meoh * 1e3, ac * 1e3, PH_T2))
t2 = {}

def per(d, n):
    return d / n if n else float('nan')

for k, st in RXN.items():
    vals = [insitu(st, c['pH2'], c['pCH4'], c['pCO2'], meoh, ac, PH_T2) for c in (T2_lo, T2_hi)]
    nMe, nH2, nP = DIV[k]
    ne = 6 * nMe + 2 * nH2
    print("  %-45s per rxn %7.1f/%7.1f | per mol MeOH %7.1f/%7.1f | per mol H2 %7.1f/%7.1f | per mol CH4/Ac %7.1f/%7.1f | per mol e- %6.2f/%6.2f (ne %2d)" % (
        k, vals[0], vals[1], per(vals[0], nMe), per(vals[1], nMe), per(vals[0], nH2), per(vals[1], nH2), per(vals[0], nP), per(vals[1], nP),
        per(vals[0], ne), per(vals[1], ne), ne))
    t2[k] = dict(rxn=vals, per_MeOH=[per(v, nMe) for v in vals], per_H2=[per(v, nH2) for v in vals], per_P=[per(v, nP) for v in vals],
                 per_e=[per(v, ne) for v in vals], ne=ne)
out['T2'] = t2

print("\nACETICLASTIC vs HYDROGENOTROPHIC, per mol CH4, by date (low / high gas case)")
st6, st0 = RXN['R6 aceticlastic methanogenesis'], RXN['R0 hydrogenotrophic methanogenesis']
series = {}
for d in ('T2, July 2020', 'October 2022', 'T3, October 2023', 'T4, March 2024', 'April 2025'):
    g_ac, pH, _ = LC[d]
    a = ac_ion(g_ac, pH)
    lo, hi = GAS[d]
    dg6 = [insitu(st6, c['pH2'], c['pCH4'], c['pCO2'], 1, a, pH) for c in (lo, hi)]
    dg0 = [insitu(st0, c['pH2'], c['pCH4'], c['pCO2'], 1, a, pH) for c in (lo, hi)]
    thr = {tg: [c['pCH4'] * c['pCO2'] / (10 ** (-pH) * math.exp((tg - std(st6)) / RT)) * 1e3 for c in (lo, hi)] for tg in (-20, -10)}
    print("  %-18s acetate %6.1f mM pH %4.2f | H2 %.2f-%.2f CO2 %.3f-%.3f CH4 %.1f-%.1f bar | aceticlastic %6.1f/%6.1f | hydrogenotrophic %7.1f/%7.1f | acetate for -20: %.0f-%.0f mM, for -10: %.1f-%.1f mM" % (
        d, a * 1e3, pH, lo['pH2'], hi['pH2'], lo['pCO2'], hi['pCO2'], lo['pCH4'], hi['pCH4'], dg6[0], dg6[1], dg0[0], dg0[1],
        thr[-20][0], thr[-20][1], thr[-10][0], thr[-10][1]))
    series[d] = dict(acetate_mM=a * 1e3, pH=pH, gas=[lo, hi], aceticlastic=dg6, hydrogenotrophic=dg0, thr=thr)
out['series'] = series

print("\nFe-ADH H2 THRESHOLD (Supplementary Note 1 constants)")
dG_meoh_hcho = 27.0 + RT * math.log(1e-6 / MEOH_T2)
K_hyd = 1 / 9.42e-4   # NAD+/NADH ratio at 1 bar H2 (Supplementary Note 1)
for p in (3.99, 5.57):
    print("  pH2 %.2f bar: net %6.1f kJ/mol" % (p, dG_meoh_hcho + RT * math.log(K_hyd * p)))
p_thr = math.exp(-dG_meoh_hcho / RT) / K_hyd
print("  net = 0 at pH2 = %.1f mbar = %.2f kPa; 4.0 bar is %.0fx, 5.6 bar %.0fx above it" % (p_thr * 1e3, p_thr * 100, 4.0 / p_thr, 5.6 / p_thr))
out['feadh_threshold_bar'] = p_thr

here = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(here, 'routes_insitu_series_output.json'), 'w') as f:
    json.dump(out, f, indent=1, default=float)
