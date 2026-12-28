# Figure 1A: resistance patterns at treatment failure

Supports Figure 1A of B1 and its caption. The figure shows, for each of ten
historical regimens, which drugs had lost activity by the time a patient's
failure genotype was taken, with each line one patient.

Every number in the caption reproduces from the aggregate shipped here.

| Claim in the caption | Computed |
|---|---|
| ten panels, one regimen each | 10 |
| n = 6,698 patients | 6,698 |
| 83–1,898 per panel | 83–1,898 |
| most frequent nested combination, 87–99% of patients | 87–99% |

## What the panels contain

| Regimen | n | Nested combination | Failure order |
|---|---|---|---|
| 3TC,AZT,EFV | 1,127 | 95.6% | EFV > 3TC > AZT |
| 3TC,EFV,TDF | 1,898 | 98.3% | EFV > 3TC > TDF |
| 3TC,D4T,NVP | 1,717 | 97.9% | NVP > 3TC > D4T |
| EFV,FTC,TDF | 1,007 | 99.0% | EFV > FTC > TDF |
| 3TC,AZT,NFV | 183 | 92.3% | 3TC > NFV > AZT |
| 3TC,AZT,LPV | 201 | 95.0% | 3TC > AZT > LPV |
| 3TC,AZT,IDV | 148 | 87.2% | 3TC > IDV > AZT |
| 3TC,D4T,LPV | 174 | 98.9% | 3TC > LPV > D4T |
| 3TC,ABC,AZT | 160 | 98.8% | ABC > 3TC > AZT |
| 3TC,AZT,DDI | 83 | 90.4% | 3TC > DDI > AZT |

**The failure order** is the drugs ranked by how often each has failed across
that regimen's patients. **The nested combination** is the share of patients
whose set of failed drugs is exactly the first *k* drugs in that order, with
nothing skipped — the dark purple band in the figure. A high share means
patients are strung out along one sequence rather than scattered across the
possible combinations, which is the observation the whole proposal starts from.

Note the panels do not all lead with the same drug: lamivudine leads under the
protease-inhibitor regimens and comes second under the non-nucleoside ones.
That contrast is the example B1 gives in *The challenge*.

## Cohort and filters

Patients with a recorded three-drug regimen and a failure genotype from the
public [Stanford HIV Drug Resistance Database](https://hivdb.stanford.edu/):

- a drug counts as failed at Stanford HIVdb level 3 or above;
- sequences flagged SEVERE_WARNING or CRITICAL are dropped;
- a regimen needs at least 80 patients to be drawn;
- patients carrying a resistance mutation against a drug class their own
  regimen does not target are removed, since those mutations came from earlier
  unrecorded therapy or from transmission rather than from the regimen shown.
  **691 patients** are removed across the cohort by this rule.

That last filter is why these counts are lower than a table built without it.
It matters most for the protease-inhibitor regimens, where patients often carry
non-nucleoside mutations from previous treatment: 3TC,AZT,LPV has 354 patients
before the filter and 201 after.

## Reproducing

The aggregate in `data/` is what the caption rests on, and the check runs on it
alone:

```sh
cd figure-1a
uv run --with pandas python src/verify_claims.py
```

To rebuild that aggregate from the patient-level records, which this repository
does not redistribute:

```sh
uv run --with pandas python src/build_panel_summary.py /path/to/records
```

## Files

| Path | What it is |
|---|---|
| `data/fig1a_panels.csv` | One row per panel: regimen, patient count, nested-combination share, failure order |
| `src/build_panel_summary.py` | Rebuilds that aggregate from patient-level records |
| `src/verify_claims.py` | Checks the caption against the aggregate |
| `results/claims_check.csv` | Its output |

## Provenance

`build_panel_summary.py` is a standalone reimplementation of the filtering in
the author's `ordering_figures.R`, which draws the figure itself. It does not
import or run that script and writes nothing outside this directory. The two
agree independently: both remove the same 691 patients, and the ten panel
counts here match those recorded in the figure's own key file.
