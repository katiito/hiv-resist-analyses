# Specific epistasis: how much pairing between resistance mutations survives a control for co-selection?

Supports the *Specific epistasis* paragraph of B1.

Two mutations that appear together in the same virus need not interact. Patients
who accumulate one resistance mutation tend to accumulate others, and a regimen
that selects one drug's mutations selects them all at once. Either effect makes
an unrelated pair look coupled. The question is how many pairs still look
coupled once that is controlled.

**Answer: about a third.** Of 575 mutation pairs, 190 show evidence of linkage
disequilibrium after the control, and the survivors are strongly enriched for
pairs that confer resistance to the same drug class.

## Cohort and method

The cohort is drawn from the public
[Stanford HIV Drug Resistance Database](https://hivdb.stanford.edu/): patients
with a recorded three-drug regimen and a failure genotype, after sequence
quality control, and after removing patients carrying a mutation against a drug
class their own regimen does not target. That leaves **11,300 patients on 18
regimens**, 691 patients having been removed.

Mutation positions carried by enough patients give **40 positions** across
protease and reverse transcriptase. Every pair of positions carried together by
at least 10 patients is tested: **575 pairs** of the 780 possible.

Each pair is tested twice:

- **Crude.** Odds ratio of co-occurrence across all eligible patients.
- **Adjusted.** Mantel–Haenszel odds ratio stratified by *regimen × burden bin*,
  where burden is the number of DRM positions the patient carries **other than
  the two being tested**. Regimen controls which drugs did the selecting; burden
  is a proxy for how far down the resistance path the patient has travelled.

The contrast is the result. The median pair falls from a crude odds ratio of
1.77 to an adjusted 1.22, and the share above 2 falls from 43 per cent to 20 per
cent. Most apparent coupling was shared treatment history.

A pair counts as showing **linkage disequilibrium** if its adjusted odds ratio
lies outside [0.5, 2] with a Benjamini–Hochberg adjusted p below 0.05.

## Results

| | pairs | share |
|---|---|---|
| Positive LD, adjusted OR > 2 | 114 | 20% |
| Negative LD, adjusted OR < 0.5 | 76 | 13% |
| **Any linkage disequilibrium** | **190** | **33%** |
| Shown independent, 95% CI inside [0.5, 2] | 242 | 42% |
| Unresolved, interval too wide to decide | 143 | 25% |

The 42 per cent is a measured result rather than an absence of data: the median
pair can resolve an odds ratio of 1.35.

**Within-class enrichment.** 134 of the 190 pairs (71%) join two mutations of
the same drug class, against 47% of all 575 pairs tested — odds ratio 4.5,
Fisher p = 5 × 10⁻¹⁶. Pairs that survive the control tend to be pairs acting on
the same drug, which is what specific epistasis would predict and what
co-selection alone would not.

**The strongest associations.** All 12 of the strongest positive pairs are
within-class, and they fall into recognised clusters: the Q151M complex
(Q151M–F116Y, Q151M–F77L, F116Y–F77L), the TAM-1 pathway with its accessory
mutations (M41L–L210W–T215Y, E44D), a protease pair (V82A–I54V), an NNRTI pair
(V106M–F227L) and K65R–S68G.

> **One claim in B1 is not settled by these data.** Whether each of those 12 is
> a *documented non-additive* combination is a literature question, and this
> repository does not answer it. The `biswas` column in the data flags only the
> pairs tabulated in Biswas et al. (PNAS 2024) figure 5B, which is 2 of the 12
> and a narrower criterion than the claim. Verify against the cited sources
> before relying on the sentence.

**A caution on reading the headline.** "Only a third show evidence of linkage
disequilibrium" is not the same as "two thirds are independent". 242 pairs
(42%) are positively shown independent; 143 (25%) are simply unresolved.

## Reproducing

```sh
cd specific-epistasis
uv run --with pandas --with scipy python src/verify_claims.py
```

This checks every number quoted in B1 against the shipped table and writes
`results/claims_check.csv`. Output at the time of writing: all ten checks agree.

## Files

| Path | What it is |
|---|---|
| `data/drm_pair_cooccurrence.csv` | One row per tested pair (575): counts, crude and adjusted odds ratios, confidence interval, p and q, class and relation |
| `data/drm_pair_crossclass.csv` | Supporting test: named pairs compared between patients whose regimen does and does not include an NNRTI |
| `src/verify_claims.py` | Reproduces the B1 numbers from the table |
| `results/claims_check.csv` | Its output |

### Column notes

- `n_eligible` is the denominator for that pair, from 995 to 11,217. It is at
  most the cohort size because a pair spanning protease and reverse
  transcriptase uses only patients with both genes sequenced.
- `or_crude`, `or_adj` — unadjusted and burden-adjusted odds ratios; `lo`, `hi`
  are the Robins–Breslow–Greenland 95% interval on the adjusted one.
- `relation` — `shared drug` (both raise the Stanford score of a drug in
  common), `same class` (same class, no shared drug), `accessory` (one has no
  standalone score) or `cross class`.
- `resolution` — the smallest odds ratio that pair could have resolved.

## Provenance

The aggregate table is produced upstream by `drm_pair_cooccurrence.R` and
`drm_pair_tests.R` in the author's analysis folder, which read patient-level
Stanford records. Those records are **not** redistributed here and the cohort
construction (11,300 patients, 18 regimens) cannot be recomputed from the
shipped file; it is reported from the upstream method. Everything in the results
table above is recomputed from the shipped file by `src/verify_claims.py`.

The adjusted Mantel–Haenszel calculation was checked against R's
`mantelhaen.test` for three pairs, agreeing exactly.
