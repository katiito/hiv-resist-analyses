"""Rebuild the per-panel aggregate behind Figure 1A of B1, independently.

This is a standalone reimplementation of the filtering in the upstream
`ordering_figures.R`. It does not import or run that script, and it writes
nothing outside this directory, so the upstream figures are left alone.

It reads patient-level Stanford records, which are NOT redistributed in this
repository, and writes the aggregate that is: one row per figure panel with
the patient count and the share of patients whose failed drugs form a nested
prefix of the regimen's failure order.

Usage:
    uv run --with pandas python src/build_panel_summary.py [PREDICTION_DIR]

Filters, matching the upstream analysis:
  * a drug counts as failed at Stanford HIVdb level 3 or above
  * sequences flagged SEVERE_WARNING or CRITICAL are dropped
  * a regimen needs at least 80 patients to be drawn
  * patients carrying a resistance mutation against a drug class their own
    regimen does not target are removed
"""

import pathlib
import re
import sys

import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent.parent
DEFAULT_DATA = pathlib.Path(
    "/Users/katiito/Library/CloudStorage/Dropbox/Work/HIV_drugresistance/Prediction"
)
DATA = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_DATA
OUT = HERE / "data" / "fig1a_panels.csv"

RES_LEVEL = 3
MIN_N = 80

# The ten panels of fig1_antibiogram_A4width, in the order they are drawn.
PANELS = [
    "3TC,AZT,EFV", "3TC,EFV,TDF", "3TC,D4T,NVP", "EFV,FTC,TDF",
    "3TC,AZT,NFV", "3TC,AZT,LPV", "3TC,AZT,IDV", "3TC,D4T,LPV",
    "3TC,ABC,AZT", "3TC,AZT,DDI",
]

# Which class each drug in a regimen targets.
DRUG_CLASS = {
    "3TC": "NRTI", "FTC": "NRTI", "AZT": "NRTI", "D4T": "NRTI", "DDI": "NRTI",
    "ABC": "NRTI", "TDF": "NRTI", "EFV": "NNRTI", "NVP": "NNRTI",
    "LPV": "PI", "ATV": "PI", "IDV": "PI", "NFV": "PI", "SQV": "PI",
    "DRV": "PI", "FPV": "PI", "APV": "PI", "TPV": "PI",
}

summ = pd.read_csv(DATA / "sierra_patient_summary.csv", low_memory=False)
qc = pd.read_csv(DATA / "sierra_sequence_qc.csv", low_memory=False)
muts = pd.read_csv(DATA / "sierra_mutations.csv", low_memory=False)

# ---- sequence quality control ------------------------------------------
bad = set(qc.loc[qc.warnings.fillna("").str.contains("SEVERE_WARNING|CRITICAL"), "PtID"])
summ = summ[~summ.PtID.isin(bad)]


def level_col(drug):
    """Protease inhibitors are scored boosted; amprenavir as fosamprenavir."""
    alias = {"APV": "FPV"}
    d2 = alias.get(drug, drug)
    for c in (f"level_{drug}", f"level_{drug}/r", f"level_{d2}", f"level_{d2}/r"):
        if c in summ.columns:
            return c
    return None


# ---- patients carrying a mutation against an untargeted class -----------
m = muts[muts.PtID.isin(summ.PtID) & muts.is_drm.astype(bool)].copy()
ref_aa = m.mutation.str.slice(0, 1)
aa_part = (m.mutation.str.replace(r"^[A-Z][0-9]+", "", regex=True)
                     .str.replace(r"_.*$", "", regex=True))
# A mixture that still contains the consensus residue is not a clean call.
contains_ref = pd.Series([r in a for r, a in zip(ref_aa, aa_part)], index=m.index)
is_wt_mix = (aa_part.str.len() > 1) & contains_ref
m = m[~is_wt_mix]

m["class"] = None
m.loc[m.mutation_type == "NRTI", "class"] = "NRTI"
m.loc[m.mutation_type == "NNRTI", "class"] = "NNRTI"
m.loc[m["class"].isna() & (m.gene == "PR"), "class"] = "PI"
m.loc[m["class"].isna() & (m.gene == "IN"), "class"] = "INSTI"
m = m.dropna(subset=["class"])

reg_of = dict(zip(summ.PtID, summ.full_regimen))
off = set()
for pid, cls in m[["PtID", "class"]].drop_duplicates().itertuples(index=False):
    rg = reg_of.get(pid)
    if not isinstance(rg, str):
        continue
    if cls not in {DRUG_CLASS.get(d) for d in rg.split(",")}:
        off.add(pid)
print(f"Patients removed for an off-regimen mutation: {len(off)}")


def panel(rg):
    drugs = rg.split(",")
    cols = [level_col(d) for d in drugs]
    if any(c is None for c in cols):
        return None
    d = summ.loc[summ.full_regimen == rg, ["PtID"] + cols].copy()
    d.columns = ["PtID"] + drugs
    for x in drugs:
        d[x] = pd.to_numeric(d[x], errors="coerce")
    d = d.dropna()
    if len(d) < MIN_N:
        return None
    d = d[~d.PtID.isin(off)]
    if len(d) < MIN_N:
        return None
    fail = {x: d[x] >= RES_LEVEL for x in drugs}
    # Drugs are ordered by how often they fail: that order IS the ladder.
    order = sorted(drugs, key=lambda x: -fail[x].mean())
    mat = pd.DataFrame({x: fail[x] for x in order}).to_numpy()
    # On the ladder: the failed drugs are exactly the first k in that order,
    # so nothing in the sequence is skipped.
    def nested(row):
        k = int(row.sum())
        return list(row) == [True] * k + [False] * (len(row) - k)

    on_path = sum(nested(r) for r in mat) / len(mat)
    return dict(regimen=rg, n=len(d), on_path=round(on_path, 4),
                ladder="  >  ".join(order))


rows = [r for r in (panel(rg) for rg in PANELS) if r]
out = pd.DataFrame(rows)
OUT.parent.mkdir(exist_ok=True)
out.to_csv(OUT, index=False)

print(out.to_string(index=False))
print()
print(f"panels: {len(out)}")
print(f"total patients: {out.n.sum():,}")
print(f"per panel: {out.n.min()}-{out.n.max():,}")
print(f"nested combination: {100 * out.on_path.min():.0f}-{100 * out.on_path.max():.0f}%")
print(f"\nWritten: {OUT.relative_to(HERE)}")
