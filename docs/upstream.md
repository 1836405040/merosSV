# Regional HiFi family discovery

The integrated command runs regional discovery and family review on Linux. It requires Python 3.10+, g++ with C++17 and zlib headers, `/usr/bin/prlimit` and hifiasm. Install the optional Python dependencies from the checkout.

```sh
python -m pip install '.[upstream]'
merossv run --config family.json --out results/run1
```

## Input files

Use absolute paths in a private JSON file. The first parent supplies paternal markers and the second supplies maternal markers. Provide at least one child. Sample names must match the BAM read group SM field and contain only letters, digits, underscores or hyphens.

```json
{
  "reference": "/inputs/reference.fa",
  "core_bed": "/inputs/centromere_cores.bed",
  "chromosomes": ["chr19"],
  "parents": ["dad", "mom"],
  "children": ["kid"],
  "bams": {
    "dad": "/inputs/dad.bam",
    "mom": "/inputs/mom.bam",
    "kid": "/inputs/kid.bam"
  },
  "yak": {"dad": "/inputs/dad.yak", "mom": "/inputs/mom.yak"},
  "assemblies": {
    "dad": ["/inputs/dad.h1.fa", "/inputs/dad.h2.fa"],
    "mom": ["/inputs/mom.h1.fa", "/inputs/mom.h2.fa"],
    "kid": ["/inputs/kid.h1.fa", "/inputs/kid.h2.fa"]
  },
  "hifiasm": "/opt/bin/hifiasm",
  "threads_per_assembly": 8,
  "parallel_assemblies": 1,
  "assembly_memory_gib": 100,
  "workers": 8
}
```

Use indexed, coordinate-sorted HiFi BAMs with complete read sequences, qualities and movie/ZMW identifiers. The reference and each full haplotype FASTA need matching .fai indexes. Supply plain, uncompressed haplotype FASTAs with distinct contig identifiers within each file. Supply whole-sample parental yak databases produced from the corresponding HiFi samples. The command does not create these databases or full assemblies. Check sample identity and provenance before use. Budget the assembly memory limit and assembly threads per concurrent assembly. The worker count limits later process pools separately.

## Discovery and review

Steps 1–5 write to `results/run1/baseline/`. Paths below are relative to that directory. Step 6 writes the final tables in `results/run1/`.

1. Supply unexpanded, zero-based, half-open centromere core intervals on the same reference. The workflow adds 500 kb on each side and the two terminal 500 kb windows, merges overlaps and refuses whole-chromosome targets. Inspect `native12_v15/targets.bed`. These intervals define recruitment. A reported chromosome identifies the recruitment pool, without guaranteeing a unique reference breakpoint.
2. Recover complete reads overlapping these intervals, deduplicate read names per chromosome and assemble each family member with hifiasm. Parental yak markers guide child phasing. A missing requested assembly stops the run. A chromosome omitted from the configuration has no reported sensitivity.
3. Search regional child and parent contigs for 50–100,000 bp insertions and deletions with at least 8 kb of exact context on each side. Retain 20 kb flanks for paired paths. Separate distinct parental sequences for the same child interval. Shared structures contribute controls. No event labels or truth coordinates are required.
4. Test flank probes, whole-read alignments and alternative placements. Evaluate sibling support where available, other-parent paths, empirical error simulations and counterfactual replay. Full assemblies provide placement context only. The exact-context requirement can miss nearby differences and poorly assembled repeats.
5. Collapse equivalent models, count distinct junction-supporting molecules and write the [five evidence tables](evidence.md) in `evidence/`. The v0.2.1 rule produces the intermediate `baseline/review.tsv`.
6. Reconsider locally discovered allele pairs against full haplotypes and reads. Use the [integrated decision rules](review.md) to write the final `results/run1/review.tsv`. Every retained event remains `UNRESOLVED`.

## Recovery and existing research runs

Check the top-level `status.json` for `phase: complete`. Inspect `family.log`, `baseline/status.json`, `baseline/upstream.log` and the assembler logs on failure. Reissue the same command with `--resume` after interruption. This resumes baseline stages if needed and restarts family competition in a fresh work directory. Choose a new output directory after completion or if any input or code changes.

To restart at step 6, use `merossv run --from-run results/run1/baseline --out results/run2`. Only completed BAM or panel baselines are supported. Preserve the configuration, input paths and indexes, intermediate files and compiled workers. Use only trusted local runs: these directories include executable programs, Python pickles, private sequences and sample identifiers.

## Baseline command

For steps 1–5 alone use `merossv-upstream --config family.json --out results/baseline-only`. The following modes and paths apply to that command only.

| Mode | Starting point |
| --- | --- |
| bam (default) | Indexed BAMs, masks, marker databases and full haplotypes |
| panel | Existing native12_v15 regional FASTQs and assembly manifests. Redo discovery and later stages |
| junctions | Existing native12_v15 through v17 models and molecule data. Rebuild junctions and multi-copy context |
| reuse | Existing v16 molecules, v17 primary table and v18 validated junctions, copy placements and parent flags |

For the last three modes add `--mode MODE --data-root /path/to/prior-run`. Only reuse mode can omit the family configuration. Cached modes assume immutable files from the same family, reference and scope. The new run writes its own outputs. A completed run has phase `complete` in status.json and a summary.json with source and result digests. Check the mode when reporting reproducibility.

Run `MEROSSV_INTEGRATION=1 python -m unittest discover -s tests` on Linux to exercise a synthetic trio with an indexed BAM per sample and a fixed assembly fixture. This tests discovery and review independently of hifiasm accuracy.
