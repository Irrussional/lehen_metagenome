import sys

import pandas as pd

TP = ["T1c", "T2", "T3", "T4"]
new = pd.read_csv(sys.argv[1], sep="\t").set_index("mag_id")
rec = pd.read_csv(sys.argv[2], sep="\t").set_index("timepoint").recruited_pct

print("=== checks ===")
ok = len(new) == 49
print("49 rows:", len(new))
for t in TP:
    s = new[f"{t}_RA"].sum()
    c = abs(s - rec[t]) < 0.01
    ok &= c
    print(f"{t}: sum RA {s:.4f} vs recruited {rec[t]:.2f}  ok={c}")
print("ALL CHECKS PASS" if ok else "CHECK FAILURE")

print("\n=== share of reads recruited (%) ===")
for t in TP:
    print(f"{t}: {rec[t]:.2f}")

def bc(df, a, b):
    x = df[f"{a}_RA"] / df[f"{a}_RA"].sum()
    y = df[f"{b}_RA"] / df[f"{b}_RA"].sum()
    return (x - y).abs().sum() / (x + y).sum()

print("\n=== Bray-Curtis (RA renormalised to 100 %) ===")
for a, b in [("T1c", "T2"), ("T2", "T3"), ("T3", "T4"), ("T1c", "T4")]:
    print(f"{a}-{b}: {bc(new, a, b):.4f} ({bc(new, a, b):.2f})")

def ra(name, t):
    r = new[new.display_name == name]
    assert len(r) == 1, name
    return float(r[f"{t}_RA"].iloc[0])

QUOTED = [
    ("Methanobacterium formicicum", "T1c", 1), ("Methanobacterium formicicum", "T2", 1),
    ("Methanobacterium sp000499765", "T1c", 2), ("Methanobacterium sp000499765", "T2", 2),
    ("UBA117", "T1c", 2), ("UBA117", "T2", 2),
    ("Acetomicrobium sp002385485", "T1c", 1), ("Acetomicrobium sp002385485", "T3", 1),
    ("Acetomicrobium sp002385485", "T4", 1),
    ("Aminithiophilus sp016756725", "T1c", 2), ("Aminithiophilus sp016756725", "T2", 2),
    ("Methanomassiliicoccus", "T4", 2), ("DTU008", "T1c", 2), ("DTU008", "T2", 2),
    ("Methanosarcina mazei", "T1c", 2), ("Methanosarcina mazei", "T2", 1),
    ("Methanosarcina mazei", "T3", 1), ("Methanosarcina mazei", "T4", 1),
]
print("\n=== per-MAG RA quoted in Section 3.1 ===")
for name, t, dp in QUOTED:
    print(f"{name} {t}: {ra(name, t):.{dp}f}")
print(f"M. formicicum fold decrease T1->T2: "
      f"{ra('Methanobacterium formicicum', 'T1c') / ra('Methanobacterium formicicum', 'T2'):.2f}")
print(f"M. mazei fold increase T1->T2: {ra('Methanosarcina mazei', 'T2') / ra('Methanosarcina mazei', 'T1c'):.1f}")

def gsum(g, t):
    return new.loc[new.guild == g, f"{t}_RA"].sum()

print("\n=== guild totals (% RA) ===")
for g in sorted(new.guild.unique()):
    print(f"{g} (n {int((new.guild == g).sum())}): " + "  ".join(f"{t} {gsum(g, t):.2f}" for t in TP))
meth = ["Hydrogenotrophic methanogen", "Methylotrophic methanogen", "Versatile methanogen"]
print(f"T2: fermenters {gsum('Fermenter', 'T2'):.2f}; methanogens + homoacetogens + sulfate/sulfur respirers "
      f"{sum(gsum(g, 'T2') for g in meth + ['Homoacetogen', 'Sulfate/sulfur respirer']):.2f}")

print("\n=== Acetomicrobium against the other fermenters, T1 -> T2 ===")
fe = new[new.guild == "Fermenter"]
a = fe[fe.display_name == "Acetomicrobium sp002385485"]
rest = fe.drop(a.index)
print(f"other fermenters n={len(rest)}; Acetomicrobium fold {a.T2_RA.sum() / a.T1c_RA.sum():.2f}, "
      f"others fold {rest.T2_RA.sum() / rest.T1c_RA.sum():.2f}, "
      f"relative {(a.T2_RA.sum() / a.T1c_RA.sum()) / (rest.T2_RA.sum() / rest.T1c_RA.sum()):.2f}")
