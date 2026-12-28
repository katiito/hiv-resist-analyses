"""Check the Figure 1A caption of B1 against the panel aggregate.

Reads data/fig1a_panels.csv, which build_panel_summary.py produces from the
patient-level records, and checks each number the caption quotes. Writes
results/claims_check.csv.

Run:  uv run --with pandas python src/verify_claims.py
"""

import csv
import pathlib

import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent.parent
PANELS = HERE / "data" / "fig1a_panels.csv"
OUT = HERE / "results" / "claims_check.csv"

d = pd.read_csv(PANELS)

rows = [
    ("panels (one historical regimen each)", 10, len(d)),
    ("total patients", 6698, int(d.n.sum())),
    ("smallest panel", 83, int(d.n.min())),
    ("largest panel", 1898, int(d.n.max())),
    ("most frequent nested combination, lowest (%)", 87, round(100 * d.on_path.min())),
    ("most frequent nested combination, highest (%)", 99, round(100 * d.on_path.max())),
]

print(f"{'claim in the Figure 1A caption':48} {'in B1':>8} {'computed':>9}")
print("-" * 68)
ok = True
for label, claimed, got in rows:
    agrees = claimed == got
    ok &= agrees
    print(f"{label:48} {claimed:>8} {got:>9}{'' if agrees else '   <-- DIFFERS'}")

print()
print("Per panel:")
print(f"  {'regimen':14} {'n':>6} {'nested %':>9}   failure order")
for _, r in d.iterrows():
    print(f"  {r.regimen:14} {int(r.n):6d} {100 * r.on_path:8.1f}%   {r.ladder}")

print()
print("All caption numbers reproduce." if ok else "MISMATCH: see the flagged rows above.")

OUT.parent.mkdir(exist_ok=True)
with OUT.open("w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["claim", "value_in_B1", "value_computed", "agrees"])
    for label, claimed, got in rows:
        w.writerow([label, claimed, got, claimed == got])
print(f"Written: {OUT.relative_to(HERE)}")
