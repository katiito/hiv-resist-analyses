"""Reproduce the claims in the B1 'Specific epistasis' paragraph about whether
changing one drug in a three-drug regimen reverses the order of the other two.

Reads the aggregate pair table in ../data and checks each number quoted in the
proposal. Writes results/claims_check.csv.

Run:  uv run --with pandas --with scipy python src/verify_claims.py
"""

import csv
import pathlib

import pandas as pd
from scipy.stats import fisher_exact

HERE = pathlib.Path(__file__).resolve().parent.parent
PAIRS = HERE / "data" / "pairwise_order.csv"
OUT = HERE / "results" / "claims_check.csv"

d = pd.read_csv(PAIRS)

n_regimens = d.regimen.nunique()

# Pairs seen with two or more different third drugs: the only ones that can
# show a reversal at all.
comparable = d.groupby("pair").filter(lambda g: len(g) >= 2)
n_pairs = comparable.pair.nunique()

# A reversal means the same pair has P(A first) on both sides of 0.5.
flips = []
for pair, g in comparable.groupby("pair"):
    g = g.dropna(subset=["pA"])
    if len(g) >= 2 and g.pA.min() < 0.5 < g.pA.max():
        flips.append(pair)

# The worked example in B1: lamivudine with zidovudine.
az = d[d.pair == "3TC|AZT"].sort_values("pA")
az_same_direction = int((az.pA > 0.5).sum())

rows = [
    ("historical regimens analysed", 22, n_regimens),
    ("drug pairs seen with 2+ companion drugs", None, n_pairs),
    ("pairs whose order reverses with the third drug", 0, len(flips)),
    ("regimens containing lamivudine and zidovudine", 7, len(az)),
    ("  of those, 3TC-before-AZT more common", 7, az_same_direction),
]

print(f"{'claim':52} {'in B1':>8} {'computed':>9}")
print("-" * 72)
for label, claimed, got in rows:
    c = "-" if claimed is None else claimed
    flag = "" if claimed is None or claimed == got else "   <-- DIFFERS"
    print(f"{label:52} {str(c):>8} {got:>9}{flag}")

print()
print("Lamivudine against zidovudine, by companion drug:")
print(f"  {'+drug':>6} {'regimen':16} {'n':>6} {'P(3TC first)':>13}   discordant")
for _, r in az.iterrows():
    print(f"  {r.third:>6} {r.regimen:16} {int(r.n):6d} {r.pA:13.3f}   {int(r.nA)} v {int(r.nB)}")

lo, hi = az.iloc[0], az.iloc[-1]
odds, p = fisher_exact([[int(lo.nA), int(lo.nB)], [int(hi.nA), int(hi.nB)]])
print(f"\nThe margin varies strongly even though the direction does not:")
print(f"  +{lo.third} ({int(lo.nA)} v {int(lo.nB)}) against +{hi.third} ({int(hi.nA)} v {int(hi.nB)}):"
      f" Fisher p = {p:.1e}")

print()
print("Every comparable pair, lowest and highest P(A first) across companions:")
for pair, g in comparable.groupby("pair"):
    g = g.dropna(subset=["pA"])
    if len(g) < 2:
        continue
    g = g.sort_values("pA")
    a = g.iloc[0]
    print(f"  {pair:12} {a.A:>5} first: {g.pA.min():.3f} (+{g.iloc[0].third})"
          f" to {g.pA.max():.3f} (+{g.iloc[-1].third})"
          f"   {'REVERSES' if pair in flips else 'same direction'}")

OUT.parent.mkdir(exist_ok=True)
with OUT.open("w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["claim", "value_in_B1", "value_computed", "agrees"])
    for label, claimed, got in rows:
        w.writerow([label.strip(), "" if claimed is None else claimed, got,
                    "" if claimed is None else claimed == got])
print(f"\nWritten: {OUT.relative_to(HERE)}")
