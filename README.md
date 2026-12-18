# mereSV

**One review list for candidate de novo structural variants in HiFi families.**

mereSV combines child and parental evidence for structural variants in centromeric and telomeric regions. A candidate can qualify by paired molecule support, consistent parental reference copies, or additional molecules linking the two sides of a junction. Each review unit appears once, with all qualifying paths recorded.

## Getting started

Python 3.10+ is sufficient. Run the synthetic example from a checkout.

```sh
git clone https://github.com/1836405040/mereSV.git
cd mereSV
python -m meresv review \
    --units tests/demo/units.tsv \
    --segments tests/demo/segments.tsv \
    --copies tests/demo/copies.tsv \
    -o results/demo
```

The [demo](tests/demo) has five input units. Four pass, including one with two evidence paths. Compare your output with [expected.tsv](tests/demo/expected.tsv). Choose a fresh output directory for each run.

To install the `meresv` command and run the tests:

```sh
python -m pip install .
meresv --help
python -m unittest discover -s tests -v
```

## Scope

Version 0.1.0 implements **molecule counting and final review** from prepared TSV evidence. The research workflow uses HiFi reads from a child and both parents, regional assembly and copy competition. These upstream steps must already be complete. This release accepts evidence tables only. Raw BAM input and direct VCF generation are outside this release.

The development workflow selected centromere masks with 500 kb flanks and the terminal 500 kb of each chromosome. Region selection happens upstream. The review command uses no truth labels, candidate ranks or fixed output size.

## Review rules

Every path requires a unique child assembly placement, no upstream shared-risk flag, an assigned source parent and at least 100 kb of matching background on both sides in either assembly comparison.

| Evidence | Additional requirements |
|---|---|
| `PAIR` | Paired evidence tier, one parental REF placement, child ALT mass ≥8 and parental replay mass ≥5 |
| `MULTI_REF` | More than one parental REF placement, child ALT mass ≥3 and replay mass ≥2. Every expected REF copy must match for ≥100 kb per side |
| `JUNCTION` | One REF placement, child ALT mass ≥1 and REF mass ≥3. At least 3 molecules per side, 5 distinct in total and 3 additional to the existing ALT set. No flagged parental junction signal |

The three tests run in parallel logically. Failing the paired threshold leaves both other paths available. See [evidence definitions and input formats](docs/evidence.md) for details.

## Output and interpretation

- `review.tsv` contains all passing units. The `evidence` field lists every matching path.
- `summary.json` records counts, version and SHA256 checksums.
- `--audit` also writes `all_units.tsv` with both retained and held units.

Each candidate remains `UNRESOLVED`. A review decision alone cannot establish inheritance, exclude a parental allele or prove a de novo mutation.

On the four-child development panel, 17 of 656 units passed and covered 10 of 12 known events. Thresholds were informed by this panel. These results describe development-set coverage. Independent precision and sensitivity remain unmeasured. Only synthetic examples are distributed.
