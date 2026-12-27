# Background epistasis: does variation in mutation fitness cost change the predicted resistance pathway?

Supporting analysis for HIV RESIST (ERC CoG), B1, section *Background epistasis*.

## The question

When a person on three-drug HIV therapy develops resistance, which drug does the
virus escape first? A published model answers this from drug pharmacokinetics
and the properties of each drug's resistance mutation. That model assigns each
mutation a **single** fitness cost: the reduction in the virus's replicative
capacity in the absence of drug.

Measured fitness costs vary substantially with viral genetic background. This
analysis asks what that variation does to the prediction.

## Result

![Simulations reproducing the predominant resistance pattern seen in patients](results/fig-cost-variation.png)

With fitness costs fixed at their published values, the model identifies the
drug that patients predominantly fail first in **10 of 15 regimens**
(1,066 of 1,427 patients).

Letting every cost vary around its published value leaves the prediction
unchanged in 12 of the 15 regimens. In three it increases the share of
simulations reproducing the pattern seen in patients, from zero to:

| Regimen | Patients | Predominant drug in patients | Fixed cost | Cost varies (SD 0.12) | Across spreads |
|---|---|---|---|---|---|
| 3TC + AZT + LPV | 120 | 3TC | 0% | 23% | 20–27% |
| 3TC + D4T + LPV | 111 | 3TC | 0% | 24% | 20–28% |
| 3TC + NVP + TDF | 49 | NVP | 0% | 35% | 27–39% |

In two regimens (3TC + LPV + TDF, n=57; FTC + NVP + TDF, n=24) variation does
not help at all. Separately, a sweep of each cost across its whole admissible
range finds no single value that reproduces the observed outcome in either, and
for FTC + NVP + TDF no combination of all three costs does so.

In no regimen does variation change which drug the model *predominantly*
predicts. The effect is on the frequency of outcomes, not on the modal
prediction.

## Model

Fitness follows Feder et al. 2021, Equations 1, 2 and 4, which follow
Rosenbloom et al. 2012:

    r_sensitive,D(x) = 1 / (1 + (x / IC50_D) ** m_D)
    r_resistant,D(x) = (1 - s_D) / (1 + (x / (rho_D * IC50_D)) ** (m_D * (1 + sigma_D)))
    R(i, t)          = R00 * prod_D r_i,D(C_D(t)),   R00 = 10

Drug concentration decays from Cmax after a single last dose,
`C_D(t) = Cmax_D * 2 ** (-t / halflife_D)`. The predicted first failure is the
drug whose resistant genotype holds the widest **mutant selection window**: the
interval over which that genotype's reproductive ratio is both above one and
above the resident genotype's.

Each drug's composite resistance mutation takes the most resistance-prone
attributes among its single-nucleotide mutations, following Rosenbloom et al.
Mutations requiring two nucleotide changes are excluded, following Feder et al.

## How the variation is drawn

Each simulation draws every drug's cost independently from a Beta distribution
with that drug's published mean and a chosen standard deviation (0.08, 0.12 and
0.173 are reported; 0.12 in the figure).

A Beta is used rather than a uniform window **because the mean must not move**.
A uniform window of fixed half-width, clipped at zero, silently raises the mean
for any drug with a low published cost. Lopinavir's published cost is 0.05, so a
window of ±0.30 clipped at zero has a mean of 0.18, more than triple the
published value. That shift, and not the variation, is enough on its own to
change the predicted drug in the two lopinavir regimens. Preserving the mean
separates the two effects.

## What this model does not contain

- **Adherence.** Every simulated patient has the same single last dose. Feder
  et al. instead simulate ten years of dosing with missed doses.
- **Mutational accessibility.** The model has no mutation rates, so it is
  conditioned on the mutant being present, equally for every drug. Rosenbloom
  et al. seed each genotype at mutation–selection balance, with standing
  frequencies spanning 7.8e-6 (d4T) to 1.1e-3 (IDV).
- **Variation in the other two mutation parameters.** Only the fitness cost is
  varied. The fold change in IC50 (rho) and the change in dose-response slope
  (sigma) are held at their published values.
- **Interaction between mutations.** Costs are drawn independently per drug.
- **Stochasticity in the evolutionary process.** The model is deterministic
  given a set of costs; the distributions here come from repeated draws of the
  costs alone.

## A note on one input

Lopinavir's and indinavir's published fitness cost of 0.05 is not a measurement.
Rosenbloom et al. state (Supplementary Information, p.7): *"Measurements of s
that were close to 0 or negative were assumed to be caused by experimental
error, and so we set these values to s = 0.05 to represent a small cost to these
mutations."* The `cost_is_placeholder` column of `data/drug_parameters.csv`
flags the affected drugs.

## Files

```
data/drug_parameters.csv        PK and composite-mutation parameters, with source per row
data/observed_first_failure.csv Aggregate first-failure counts, 15 regimens, 1,427 patients
src/model.py                    The selection window model
src/derive_observed.py          Regenerates the aggregate from Stanford HIVDB exports
src/run_analysis.py             Runs the analysis, writes results and the figure
results/cost_variation_sensitivity.csv
results/fig-cost-variation.png / .pdf
```

## Reproducing

```sh
uv run --with matplotlib python src/run_analysis.py
```

Runs in about two minutes and rewrites everything in `results/`. The random seed
is fixed, so the numbers above are reproduced exactly.

To regenerate `data/observed_first_failure.csv` you need the Stanford HIVDB
exports, which are not redistributed here:

```sh
HIVDB_DIR=/path/to/exports uv run python src/derive_observed.py
```

## Data source

Observed first-failure counts are derived from the
[Stanford HIV Drug Resistance Database](https://hivdb.stanford.edu/). A patient
contributes when exactly one drug in their recorded regimen reaches Stanford
HIVDB resistance level 3 or above. Sequences flagged `SEVERE_WARNING` or
`CRITICAL` in quality control are excluded, as are regimens with fewer than 15
such patients.

## References

- Feder AF, Harper KN, Brumme CJ, Pennings PS. Understanding patterns of HIV
  multi-drug resistance through models of temporal and spatial drug
  heterogeneity. *eLife* 2021;10:e69032. https://doi.org/10.7554/eLife.69032
- Rosenbloom DIS, Hill AL, Rabi SA, Siliciano RF, Nowak MA. Antiretroviral
  dynamics determines HIV evolution and predicts therapy outcome.
  *Nat Med* 2012;18(9):1378–85. https://doi.org/10.1038/nm.2892
- Sampah MES, Shen L, Jilek BL, Siliciano RF. Dose-response curve slope is a
  missing dimension in the analysis of HIV-1 drug resistance.
  *PNAS* 2011;108(18):7613–18. (source of the mutation parameters tabulated by
  Rosenbloom et al.)
