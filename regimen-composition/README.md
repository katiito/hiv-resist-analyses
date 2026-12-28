# Does changing one drug in a regimen reverse the order of the other two?

Supports the claim in the B1 *Specific epistasis* paragraph that changing one
drug in a three-drug regimen does not reverse the apparent order in which
resistance to the other two arises.

If resistance to drug A is detected before resistance to drug B under regimen
ABC, is the same true under ABD? A reversal would mean the order is a property
of the regimen as a whole rather than of the drugs, and it would set a limit on
how far a model fitted to one regimen can transfer to another.

**Answer: no reversal is seen.** Across 22 regimens and 14 drug pairs that
appear with two or more companion drugs, the companion changes how strongly one
drug leads — by a factor of ten in the odds for lamivudine against zidovudine —
but never which drug leads.

## Cohort and method

Patients with a recorded three-drug regimen and a failure genotype from the
public [Stanford HIV Drug Resistance Database](https://hivdb.stanford.edu/),
using the filters of the upstream figure 1 analysis: a drug counts as failed at
HIVdb level 3 or above, sequences carrying a severe or critical quality warning
are dropped, and a regimen needs at least 80 patients. That leaves **22
regimens**.

For each drug pair {A, B} and each regimen containing both, the order is
estimated from **discordant patients** — those resistant to exactly one of A
and B:

> P(A before B) = n(A only) / (n(A only) + n(B only))

Comparing that estimate across regimens that share the pair but differ in the
third drug is the test. A reversal means the estimate falls on both sides of
0.5 for the same pair.

These are cross-sectional genotypes taken at failure, so this infers order from
discordant prevalence. It does not observe a sequence of events in time.

## Results

No pair reverses. The full comparison, lowest to highest P(first-named drug
first) across companion drugs:

| Pair | Range across companions | |
|---|---|---|
| 3TC vs AZT | 0.640 (+DDI) → 0.972 (+ABC) | same direction |
| 3TC vs EFV | 0.024 (+ABC) → 0.212 (+D4T) | same direction |
| 3TC vs NVP | 0.055 (+TDF) → 0.136 (+AZT) | same direction |
| 3TC vs D4T | 0.973 (+NVP) → 0.981 (+EFV) | same direction |
| 3TC vs LPV | 0.970 (+AZT) → 1.000 (+ABC) | same direction |
| 3TC vs TDF | 0.954 (+LPV) → 1.000 (+ATV) | same direction |
| 3TC vs NFV | 0.737 (+D4T) → 0.881 (+AZT) | same direction |
| AZT vs LPV | 0.690 (+3TC) → 0.941 (+DDI) | same direction |
| EFV vs TDF | 0.982 (+3TC) → 0.989 (+FTC) | same direction |
| FTC vs TDF | 0.985 (+EFV) → 1.000 (+DRV) | same direction |
| NVP vs TDF | 0.986 (+3TC) → 1.000 (+FTC) | same direction |
| 3TC vs ABC, ATV vs TDF, AZT vs DDI | — | too few discordant patients to inform |

**The worked example in B1.** Lamivudine appears with zidovudine in seven
regimens, and lamivudine-without-zidovudine resistance is the more common
discordant state in all seven:

| Companion | Regimen | n | P(3TC first) | discordant |
|---|---|---|---|---|
| DDI | 3TC,AZT,DDI | 93 | 0.640 | 16 v 9 |
| IDV | 3TC,AZT,IDV | 167 | 0.886 | 62 v 8 |
| LPV | 3TC,AZT,LPV | 354 | 0.910 | 122 v 12 |
| NFV | 3TC,AZT,NFV | 210 | 0.949 | 111 v 6 |
| EFV | 3TC,AZT,EFV | 1127 | 0.955 | 450 v 21 |
| NVP | 3TC,AZT,NVP | 1213 | 0.964 | 455 v 17 |
| ABC | 3TC,ABC,AZT | 182 | 0.972 | 69 v 2 |

The variation in magnitude is real and strongly significant — +DDI against +ABC
gives Fisher p = 6 × 10⁻⁵ — but it is a change of strength, not of sign. This is
why B1 says the difference in magnitude is substantial while the direction is
not reversed.

## Why the direction holds

Order is dominated by each drug's own genetic barrier — M184V for lamivudine
and emtricitabine, K103N and Y181C for the non-nucleosides — which is a property
of the drug, not of what it is paired with. The companion drug sets how quickly
the regimen fails, and so how much resistance has accumulated by the time a
genotype is taken, which moves the margins without moving the sign.

## Reproducing

```sh
cd regimen-composition
uv run --with pandas --with scipy python src/verify_claims.py
```

All five checks agree at the time of writing: 22 regimens, 0 reversals, 7
lamivudine-plus-zidovudine regimens, all 7 in the same direction.

## Files

| Path | What it is |
|---|---|
| `data/pairwise_order.csv` | One row per pair per regimen: discordant counts, P(A before B), and the same restricted to patients resistant to exactly one of the three drugs |
| `src/verify_claims.py` | Reproduces the B1 numbers from that table |
| `src/build_pairwise_order.py` | How the table was built from the patient-level records. Needs those records, which are not redistributed here |
| `src/model_pair_ordering.py` | Secondary check, not cited in B1: enumerates all 364 three-drug combinations of the 14 parameterised drugs in the selection-window model and compares the shared pair's ordering. Only two pairs change order, both by under 0.1 days between windows at the numerical floor. Needs the upstream model code |
| `results/claims_check.csv` | Output of the verification |

### Column notes

- `n` is the regimen's cohort size; `nA`, `nB` are the discordant counts and
  `pA` the resulting estimate.
- `sA`, `sB`, `psA` restrict to patients resistant to exactly one of the three
  drugs. That denominator is much smaller and, in regimens where a third drug
  fails first in almost everyone, it conditions on an unrepresentative
  minority. Two apparent reversals under that restriction (3TC against D4T with
  nevirapine, 3 v 6; AZT against DDI, 1 v 0) rest on single-figure counts and
  do not survive the fuller denominator — under which the same nevirapine
  regimen runs 723 to 20 in favour of lamivudine.

## Caveats

- Cross-sectional genotypes at failure, not observed sequences in time.
- Regimens are confounded with era, region, subtype and adherence. A companion
  drug cannot be separated from the calendar period in which it was used.
- Three pairs have too few discordant patients to be informative. They are
  uninformative rather than concordant, and the B1 wording — no *convincing*
  evidence of a reversal — reflects that.

## Provenance

The aggregate is built from patient-level Stanford records held in the author's
analysis folder. Those records are **not** redistributed here; only the
aggregate counts are. `src/build_pairwise_order.py` is the script that produced
them and documents the filters exactly.
