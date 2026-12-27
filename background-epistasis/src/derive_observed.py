"""Derive the aggregate observed first-failure counts from Stanford HIVDB exports.

The exports hold patient-level records and are NOT redistributed here. This
script regenerates data/observed_first_failure.csv from them if you hold a copy.
Set SOURCE to the directory containing sierra_patient_summary.csv,
sierra_sequence_qc.csv and regimen_half_life_order.csv.

A patient contributes to the first-failure count when exactly one drug in their
recorded regimen reaches Stanford HIVDB resistance level 3 or above. Sequences
flagged SEVERE_WARNING or CRITICAL in quality control are excluded, as are
regimens with fewer than 15 such patients.
"""
import csv, collections, os, sys

SOURCE = os.environ.get("HIVDB_DIR", "")
MIN_PATIENTS, RESISTANT_LEVEL = 15, 3

def main():
    if not SOURCE:
        sys.exit("Set HIVDB_DIR to the directory holding the Stanford HIVDB exports.")
    drugs = {r["drug"] for r in csv.DictReader(open("data/drug_parameters.csv"))}
    excluded = {r["PtID"] for r in csv.DictReader(open(f"{SOURCE}/sierra_sequence_qc.csv"))
                if "SEVERE_WARNING" in r["warnings"] or "CRITICAL" in r["warnings"]}
    patients = [r for r in csv.DictReader(open(f"{SOURCE}/sierra_patient_summary.csv"))
                if r["PtID"] not in excluded]
    header = patients[0].keys()
    def column(d):
        for c in (f"level_{d}", f"level_{d}/r"):
            if c in header:
                return c
    regimens = {r["regimen"] for r in csv.DictReader(open(f"{SOURCE}/regimen_half_life_order.csv"))}

    rows = []
    for regimen in regimens:
        ds = sorted(regimen.split(","))
        if not all(d in drugs for d in ds):
            continue
        cols = [column(d) for d in ds]
        counts, n = collections.Counter(), 0
        for r in patients:
            if r["full_regimen"] != regimen:
                continue
            try:
                flags = [int(r[c]) >= RESISTANT_LEVEL for c in cols]
            except (ValueError, KeyError):
                continue
            if sum(flags) == 1:
                n += 1
                counts[ds[flags.index(True)]] += 1
        if n < MIN_PATIENTS:
            continue
        for d in ds:
            rows.append({"regimen": regimen, "drug": d,
                         "n_first_failure": counts[d], "n_patients": n})
    rows.sort(key=lambda r: (-r["n_patients"], r["regimen"], r["drug"]))
    with open("data/observed_first_failure.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    print(f"{len({r['regimen'] for r in rows})} regimens, "
          f"{sum(r['n_first_failure'] for r in rows)} patients")

if __name__ == "__main__":
    main()
