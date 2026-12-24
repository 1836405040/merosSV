# merosSV

merosSV builds a single review list of candidate de novo insertions and deletions in HiFi families. It searches centromeres with 500 kb flanks and the terminal 500 kb of each requested chromosome. It supports one or more children with the same two parents.

**v0.3.0** combines the [v0.2.1 evidence rule](docs/evidence.md) with paired haplotype placement, read competition across repeat copies and distal chromosome anchors. The output is for manual review. All candidates remain `UNRESOLVED`; selection does not establish de novo inheritance.

## Install

Use Linux and Python 3.10 or newer for the full workflow. Install g++ with C++17 support, zlib headers, util-linux (`prlimit`) and hifiasm. From the repository:

```sh
git clone https://github.com/1836405040/merosSV.git
cd merosSV
python3 -m venv .venv
. .venv/bin/activate
python -m pip install '.[upstream]'
merossv run --help
```

## Run

Prepare a [family configuration](docs/upstream.md) with indexed HiFi BAMs, a reference and centromere mask, parental yak databases and two indexed haplotype FASTAs per family member. Full assemblies are used to check regional candidates. The program does not construct the whole-genome assemblies or yak databases.

```sh
merossv run --config family.json --out results/family
```

Start with **`results/family/review.tsv`**. The number of rows follows from the evidence; there is no quota. `conflict.tsv` separates parental assembly conflicts. `reserve.tsv` and `audit.tsv` retain decisions for follow-up. Check `status.json` for completion and `summary.json` for counts and checksums. See [decision rules and output fields](docs/review.md).

To reuse an intact, trusted BAM or panel run from `merossv-upstream`, including the baseline subdirectory from the command above:

```sh
merossv run --from-run results/family/baseline --out results/reanalysis
```

Use a new output directory for each run. `--resume` resumes interrupted baseline work or restarts family competition from the completed baseline. Keep private run directories intact.

## Development results

| Development panel | First-pass candidates | Known events represented | With original chromosome labels |
| --- | ---: | ---: | ---: |
| One trio | 13 | 10/12 | 9/12 |
| Four children with their parents, combined | 15 | 11/12 | 10/12 |

Both panels come from the same pedigree. The rules were developed with these data. Counts measure retrospective candidate overlap after chromosome assignment, not independent sensitivity, precision or confirmed de novo calls. Parental ALT-like molecules can remain in the review list. [Evaluation details](docs/review.md#development-evaluation)

## Prepared evidence and tests

The original table-only command remains available without extra Python dependencies. It applies the frozen v0.2.1 thresholds; these tables alone cannot reconstruct the new read and haplotype evidence.

```sh
python -m pip install .
merossv tests/demo -o results/demo.tsv --summary results/demo.json
python -m unittest discover -s tests
```

The synthetic demo retains four of five units ([expected output](tests/demo/expected.tsv)). The [Linux integration test](docs/upstream.md) also exercises BAM recruitment, a fixed assembly fixture, family scoring and replay.

Distribution: `meros-sv`. Module and command: `merossv`. See [releases](https://github.com/1836405040/merosSV/releases) and the [changelog](CHANGELOG.md).
