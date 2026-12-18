# mereSV

mereSV reviews candidate de novo structural variants in HiFi families. Supply a directory of prepared evidence and get a single deduplicated table of candidates for manual review.

## Getting started

Use Python 3.10 or newer. To run the synthetic example from a checkout:

```sh
git clone https://github.com/1836405040/mereSV.git
cd mereSV
python -m meresv tests/demo -o results/review.tsv
```

Four of the five example units pass. Compare the result with [expected.tsv](tests/demo/expected.tsv).

## Use your own evidence

Install with `python -m pip install .` and place [the input tables](docs/evidence.md) from one run in a directory named `evidence`. Run:

```sh
meresv evidence
```

The command writes **review.tsv** in the current directory. Use `-o file.tsv` to choose a new file. Existing files are protected.

The program counts distinct molecules when per-molecule records are present, combines these counts with parental copy placements and flanking sequence support, and evaluates each unit once. Each retained unit appears on one row. Numeric evidence stays in the table for inspection. The number of rows follows from the data, with no ranking or quota.

## Scope and interpretation

The research workflow uses HiFi data from children and both parents. Upstream analysis defines centromere masks with 500 kb flanks and the terminal 500 kb of each chromosome, assembles regional reads and tests candidate structures against competing copies. Version 0.2.0 starts from the resulting evidence tables. It does not accept raw BAM files.

Each reported candidate remains `UNRESOLVED` until its inheritance has been assessed independently. The four-child development panel produced 17 candidates from 656 units, covering 10 of 12 known events. These data informed threshold selection. Independent sensitivity and precision remain unmeasured.

Run `python -m unittest discover -s tests -v` to check the implementation.
