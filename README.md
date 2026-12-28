# HIV RESIST supporting analyses

Analysis code and data supporting the ERC Consolidator Grant proposal
*Explaining and Predicting the Evolution of HIV Drug Resistance* (HIV RESIST),
Prof. Katherine E. Atkins, University of Edinburgh.

Each directory is a self-contained analysis with its own README, inputs,
code and outputs.

| Analysis | Question | Cited in |
|---|---|---|
| [`background-epistasis/`](background-epistasis/) | Does variation in mutation fitness cost change which drug in a regimen loses activity first? | B1, *Background epistasis* |
| [`specific-epistasis/`](specific-epistasis/) | How many pairs of resistance mutations remain associated once co-selection is controlled? | B1, *Specific epistasis* |
| [`regimen-composition/`](regimen-composition/) | Does changing one drug in a regimen reverse the order in which the other two lose activity? | B1, *Specific epistasis* |
| [`figure-1a/`](figure-1a/) | Which drugs had lost activity at treatment failure, under each historical regimen? | B1, Figure 1A |

## Running anything here

Every analysis runs on Python 3.11+ and names its own dependencies in its
README. With [uv](https://docs.astral.sh/uv/):

```sh
cd background-epistasis
uv run --with matplotlib python src/run_analysis.py

cd ../specific-epistasis
uv run --with pandas --with scipy python src/verify_claims.py

cd ../regimen-composition
uv run --with pandas --with scipy python src/verify_claims.py

cd ../figure-1a
uv run --with pandas python src/verify_claims.py
```

## Data

No patient-level data is redistributed in this repository. The analyses derive
aggregate counts from public [Stanford HIV Drug Resistance Database](https://hivdb.stanford.edu/)
exports, and ship only those aggregates. Each analysis README names the source
and includes the script that regenerates the aggregate from it.

## Licence and citation

Code is released under the [MIT Licence](LICENSE). The aggregate counts in each
analysis's `data/` directory are derived from the public
[Stanford HIV Drug Resistance Database](https://hivdb.stanford.edu/); cite
Stanford HIVDB alongside this repository when reusing them.

To cite this repository, see [`CITATION.cff`](CITATION.cff).
