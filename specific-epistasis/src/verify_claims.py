"""Reproduce every quantitative claim in the B1 'Specific epistasis' paragraph.

Reads the aggregate pair table in ../data and prints a check against each
number that appears in the proposal text. Writes results/claims_check.csv.

Run:  uv run --with pandas --with scipy python src/verify_claims.py
"""

import csv
import math
import pathlib

import pandas as pd
from scipy.stats import fisher_exact

HERE = pathlib.Path(__file__).resolve().parent.parent
PAIRS = HERE / "data" / "drm_pair_cooccurrence.csv"
OUT = HERE / "results" / "claims_check.csv"

# Thresholds, as used by the analysis that produced the table.
Q = 0.05  # Benjamini-Hochberg adjusted p
HI, LO = 2.0, 0.5  # an adjusted odds ratio outside [0.5, 2] is the LD criterion

p = pd.read_csv(PAIRS)

# ---- the four groups ---------------------------------------------------
sig = p.q < Q
pos = sig & (p.or_adj > HI)  # positive linkage disequilibrium
neg = sig & (p.or_adj < LO)  # negative linkage disequilibrium
ld = pos | neg
independent = (p.lo > LO) & (p.hi < HI)  # CI rules out an effect beyond the band

# ---- within-class enrichment -------------------------------------------
# 'relation' is assigned from standalone Stanford scores: shared drug (both
# raise the score of a common drug), same class (same class, no shared drug),
# accessory (one has no standalone score), cross class.
within = p.class_a == p.class_b
tab = [
    [int((ld & within).sum()), int((ld & ~within).sum())],
    [int((~ld & within).sum()), int((~ld & ~within).sum())],
]
or_enrich, p_enrich = fisher_exact(tab)

top12 = p[pos].sort_values("or_adj", ascending=False).head(12)

rows = [
    ("pairs of DRMs tested", 575, len(p)),
    ("positions the pairs are drawn from", 40, len(set(p.site_a) | set(p.site_b))),
    ("pairs with evidence of linkage disequilibrium", 190, int(ld.sum())),
    ("  of which positive (adjusted OR > 2)", 114, int(pos.sum())),
    ("  of which negative (adjusted OR < 0.5)", 76, int(neg.sum())),
    ("LD pairs as a share of all tested (%)", 33, round(100 * ld.mean())),
    ("pairs shown independent (CI inside [0.5, 2])", 242, int(independent.sum())),
    ("within-class share of LD pairs (%)", None, round(100 * within[ld].mean())),
    ("within-class share of all tested pairs (%)", None, round(100 * within.mean())),
    ("strongest 12 pairs that are within-class", 12, int((top12.class_a == top12.class_b).sum())),
]

print(f"{'claim':52} {'in B1':>8} {'computed':>9}")
print("-" * 72)
for label, claimed, got in rows:
    c = "-" if claimed is None else claimed
    flag = "" if claimed is None or claimed == got else "   <-- DIFFERS"
    print(f"{label:52} {str(c):>8} {got:>9}{flag}")

print()
print(f"Within-class enrichment among LD pairs: OR = {or_enrich:.2f}, Fisher p = {p_enrich:.2e}")
print(f"  contingency [[LD within, LD cross], [other within, other cross]] = {tab}")

print()
print("The 12 strongest positive associations (adjusted odds ratio):")
cols = ["mut_a", "mut_b", "class_a", "class_b", "relation", "n_both", "or_adj", "lo", "hi"]
print(top12[cols].to_string(index=False, float_format=lambda v: f"{v:.1f}"))

print()
print("NOT CHECKED HERE: whether each of those 12 is a documented non-additive")
print("combination. That is a literature claim; these data cannot settle it.")
print("The 'biswas' column flags only pairs tabulated in Biswas et al. PNAS 2024")
print(f"figure 5B, which is {int(top12.biswas.sum())} of the 12 and is a narrower criterion.")

OUT.parent.mkdir(exist_ok=True)
with OUT.open("w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["claim", "value_in_B1", "value_computed", "agrees"])
    for label, claimed, got in rows:
        w.writerow([label.strip(), "" if claimed is None else claimed, got,
                    "" if claimed is None else claimed == got])
    w.writerow(["within-class enrichment odds ratio", "", round(or_enrich, 2), ""])
    w.writerow(["within-class enrichment Fisher p", "", f"{p_enrich:.3e}", ""])
print(f"\nWritten: {OUT.relative_to(HERE)}")
