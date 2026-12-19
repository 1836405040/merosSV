# merosSV

merosSV reviews candidate de novo structural variants in HiFi families. Supply prepared family evidence and get one deduplicated table of candidates for manual review.

## Getting started

Use Python 3.10 or newer. Run the synthetic example from a checkout:

```sh
git clone https://github.com/1836405040/merosSV.git
cd merosSV
python -m pip install .
merossv tests/demo -o results/review.tsv
```

Four of the five synthetic example units pass. Compare the result with [expected.tsv](tests/demo/expected.tsv).

## Use your own evidence

Place the input tables described in [docs/evidence.md](docs/evidence.md) in a directory named `evidence`. Run:

```sh
merossv evidence
```

The command writes `review.tsv` in the current directory. Use `-o file.tsv` to choose an output path.

The program counts distinct molecules when per-molecule records are supplied, combines them with parental copy placements and flanking sequence evidence, then applies one integrated review rule. Each retained unit appears once. The list size follows from the evidence, with no ranking or candidate quota.

## Scope and interpretation

The research workflow uses HiFi reads from a child and both parents. Upstream analysis selects centromere cores with 500 kb flanks and the terminal 500 kb of each chromosome, assembles regional reads and tests candidate structures against competing copies.

Version 0.2.1 starts from prepared evidence tables. Raw BAM processing, regional assembly and discovery are not yet exposed by this package.

Every reported candidate remains `UNRESOLVED` until inheritance and possible parental mosaicism are assessed independently. On the four-child development panel, the frozen rule selected 17 candidates from 656 units and overlapped 10 of 12 known events. The thresholds were informed by that same development panel, so this is not an independent estimate of accuracy. Independent precision and sensitivity remain unmeasured.

## Names

- GitHub repository: [1836405040/merosSV](https://github.com/1836405040/merosSV)
- Python distribution name: `meros-sv`
- Import module and command: `merossv`

The PyPI name was available when checked, but the package has not yet been published to PyPI. Install from a checkout with `python -m pip install .`.

Run `python -m unittest discover -s tests -v` to check the implementation.
