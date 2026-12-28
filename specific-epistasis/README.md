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

### Are those 12 documented non-additive combinations?

This is a literature question rather than a property of the table, so it was
checked separately, against two standards.

**Standard 1: does the Stanford HIVdb algorithm score the combination
non-additively?** The algorithm assigns individual mutation scores but also
carries AND-combination rules, and those rules are what make it non-additive.
Checked against the machine-readable algorithm file, HIVdb ASI version 10.2,
ALGDATE 2026-04-26 (`https://cms.hivdb.org/prod/downloads/asi/HIVDB_latest.xml`,
byte-identical to the `hivdb/hivfacts` GitHub mirror).

**Standard 2: is there published experimental or mechanistic evidence of a
non-additive interaction?**

| Pair | HIVdb combination rule | Experimental evidence |
|---|---|---|
| Q151M + F116Y | 3-way only: `77L AND 116Y AND 151ML` | Ueno 1995 |
| Q151M + F77L | 3-way only, as above | Ueno 1995 |
| F116Y + F77L | 3-way only, as above | Ueno 1995 |
| T215Y + L210W | pairwise: `210W AND 215FY => 10` | Yahi 2000 |
| T215Y + M41L | pairwise: `41L AND 215FY => 10` | Yahi 2000 |
| L210W + M41L | pairwise: `41L AND 210W => 5` | Yahi 2000 |
| T215Y + E44D | 4-way only: `41L AND 44AD AND 210W AND 215FY` | Girouard 2003 |
| E44D + M41L | 4-way only, as above | Girouard 2003 |
| L210W + E44D | 4-way only, as above | Girouard 2003 |
| S68G + K65R | pairwise: `65R AND 68GN => 5` (TDF) | Li 2020 |
| V82A + I54V | pairwise: `54ALMSTV AND 82ACFLMST => 10`, six PI rules | **none found** |
| V106M + F227L | **no rule contains both** | **none found** |

**So "all 12" is too strong, on either standard.** Eleven of the twelve are in
a HIVdb combination rule; V106M + F227L is not. The algorithm pairs residue 227
only with V106I and V106A, for example doravirine
`MAX(106I AND 227CLIVY => 15, 106A AND 227CL => 15)`; V106M is scored additively
alongside F227L. Ten of the twelve have independent experimental support.

Two further qualifications:

- **The pairwise framing overstates six of them.** Only five pairs appear in a
  genuine two-mutation rule. The three Q151M-complex pairs appear only inside
  the three-way rule, and the three E44D pairs only inside the four-way rule, so
  for those six the algorithm's non-additivity is conditional on the other
  members of the larger combination also being present.
- **V82A + I54V is not supported by the deep mutational scanning paper.** Zhang
  et al. (2020) covered sites 54 and 82 but carried I54L, I54M, V82T and V82F —
  not I54V or V82A — and named no 54–82 interaction. Its supportable general
  claims are that 86.6% of pairwise interactions between resistance-associated
  mutations are positive, with epistasis from −0.69 (M46I/L90M) to 2.34
  (L76V/V82F). For V82A with I54V the support is the HIVdb rule and the
  clustering reported by Svicher et al. (2005), not measured epistasis.

Sources, via PubMed: Ueno, Shirasaka & Mitsuya, *J Biol Chem* 1995
([10.1074/jbc.270.40.23605](https://doi.org/10.1074/jbc.270.40.23605)) — "a
single mutation, Q151M … most profoundly reduced the sensitivity … Addition of
other mutations to Q151M further reduced the sensitivity". Yahi et al.,
*J Biomed Sci* 2000 ([10.1007/BF02253366](https://doi.org/10.1007/BF02253366)) —
L210W always follows T215Y, Trp210 stabilising the Phe/Tyr215 interaction.
Girouard et al., *J Biol Chem* 2003
([10.1074/jbc.M303528200](https://doi.org/10.1074/jbc.M303528200)) — E44D raises
3TC excision only in a background of M41L, D67N, L210W and T215Y. Li et al.,
*BMC Infect Dis* 2020 ([10.1186/s12879-020-4836-z](https://doi.org/10.1186/s12879-020-4836-z))
— S68G leaves susceptibility unchanged but improves the replication fitness of
K65R mutants. Zhang et al., *PLoS Genet* 2020
([10.1371/journal.pgen.1009009](https://doi.org/10.1371/journal.pgen.1009009)).
Svicher et al., *Antimicrob Agents Chemother* 2005
([10.1128/AAC.49.5.2015-2025.2005](https://doi.org/10.1128/AAC.49.5.2015-2025.2005)).

The `biswas` column in the shipped data is a different and narrower flag: pairs
tabulated in Biswas et al. (PNAS 2024) figure 5B, which is 2 of the 12.

### Sources cited in B1 for this point

B1 does not claim a count. It says the strongest associations are concentrated
in a few recognised clusters — the Q151M multi-nucleoside complex, the TAM-1
pathway and its accessory mutations — for which laboratory studies document
effects that depend on genetic background rather than adding independently.
Two papers support that sentence directly, and both are laboratory work on
purified or cloned enzymes:

1. **Ueno, T., Shirasaka, T. & Mitsuya, H.** Enzymatic characterization of
   human immunodeficiency virus type 1 reverse transcriptase resistant to
   multiple 2′,3′-dideoxynucleoside 5′-triphosphates. *J. Biol. Chem.* **270**,
   23605–23611 (1995).
   [10.1074/jbc.270.40.23605](https://doi.org/10.1074/jbc.270.40.23605) ·
   PMID 7559526 — the Q151M clause.
2. **Girouard, M., Diallo, K., Marchand, B., McCormick, S. & Götte, M.**
   Mutations E44D and V118I in the reverse transcriptase of HIV-1 play distinct
   mechanistic roles in dual resistance to AZT and 3TC. *J. Biol. Chem.* **278**,
   34403–34410 (2003).
   [10.1074/jbc.M303528200](https://doi.org/10.1074/jbc.M303528200) ·
   PMID 12819190 — the accessory-mutation clause. A correction was published at
   *J. Biol. Chem.* **278**, 40416 (2003).

A third is optional, and earns its place by also evidencing the order in which
the complex is acquired:

3. **Shirasaka, T. et al.** Emergence of human immunodeficiency virus type 1
   variants with resistance to multiple dideoxynucleosides in patients receiving
   therapy with dideoxynucleosides. *Proc. Natl Acad. Sci. USA* **92**,
   2398–2402 (1995).
   [10.1073/pnas.92.6.2398](https://doi.org/10.1073/pnas.92.6.2398) ·
   PMID 7534421 — "the Q151M mutation developed first in vivo … followed by the
   F116Y and F77L mutations".

Yahi et al. (2000), above, is the better source for the TAM-1 pathway as an
ordered cluster, but it is a sequence-database and structural-modelling study,
so it does not belong under "laboratory studies" without widening that wording.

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
