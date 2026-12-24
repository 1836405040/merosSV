# Family review in v0.3.0

Run `merossv run --config family.json --out results/family` with the [regional inputs](upstream.md). The caller does not use known-event labels. It produces a review list, not a set of confirmed de novo genotypes.

## From local alleles to a family decision

1. Reconstruct ALT (child) and REF (putative source parent) from the local assembly ledger, including the range of equivalent shifts and 8 kb of matching sequence at both ends. Canonicalize strand and group by sequence pair, child, recruitment chromosome and source parent. The [v0.2.1 review](evidence.md) supplies baseline evidence. Additional pairs must also have been observed in local discovery.
2. For new pairs require one exact placement per allele in the respective full haplotypes. On each side test ten 5 kb windows spaced 10 kb apart, allowing up to 25 edits in a local search. Require at least six matching windows per side. A parental ALT placement matching at least six windows on either side blocks expansion before molecule scoring. Extend eligible models to 20 kb flanks.
3. Recruit reads with 151 bp probes. Even when only one side has sufficient probes, require full event coverage with flanking sequence. Compare edit distances to REF and ALT, then use 512 bp tiles to locate competing full-read alignments across the sample's haplotypes. The distance margin is the larger of 5 edits and 0.05% of read length, rounded up. Count each movie/ZMW once per sample and model. A close alternative prevents target assignment. A flank link alone does not count as a target placement.
4. Check distal 512 bp markers 150 kb to 20 Mb away on each contig. A strong collinear chain occupies at least 12 distinct 100 kb bins, spans at least 2 Mb, covers at least 70% of marked bins and has at least three times the bin count of the strongest rival chromosome. Conflicting strong sides are discordant. Weaker support needs at least 12 bins, a 1 Mb span, a majority of bins and no competing chromosome on the tested side. Change the recruitment label only if both child and source parent independently give the same strong chromosome assignment.
5. For scored models, send remaining parental full-ALT assembly hits to `CONFLICT` first. Retain baseline split-junction and multi-copy evidence. For other baseline units, require at least supporting anchors in both individuals, or one strong anchor, no discordance and at least three junction molecules on each side. Baseline and rescored counts are never added.
6. For additional pairs require at least three target child ALT and two target source-parent REF molecules. Linked parental ALT must not outnumber target source REF; linked child REF must not outnumber target child ALT. At least one anchor must be strong and the other at least supporting. Do not readmit failed baseline `A_pair` models. Require unresolved parental ALT counts to be strictly below target child ALT counts. These raw counts are a prioritization heuristic, not a coverage-adjusted parental absence test.
7. Merge redundant representations only for the same child, source, assigned chromosome and signed change when both pairs of intervals are nested on their respective haplotype contigs. Keep the representative with priority conflict, review, reserve, then defer. Preserve aliases without adding votes. There is no fixed list size.

## Reading the output

Read results only when `status.json` reports `complete`. The top-level files are:

| File | Meaning |
| --- | --- |
| `review.tsv` | Single first-pass list. All rows have `call=UNRESOLVED`. |
| `conflict.tsv` | Scored models with a parental assembly conflict, excluded from the first pass. |
| `reserve.tsv` | Models held for limited anchors, a failed baseline pair or residual parental evidence. |
| `audit.tsv` | All four queues, including `DEFER`, after scoring and collapse. Not a ledger of every discovery hit. |
| `summary.json` | Rule version, baseline and family counts, work directory and SHA-256 digests. |

`sample` and `source` identify the child and proposed source parent. `origin` is the recruitment chromosome, `chrom` the final assignment. `delta` is child minus parent length in bp. `child_pos` and `source_pos` describe assembly intervals as `haplotype:contig:start:end:reverse`, with haplotypes 1 or 2 and zero-based half-open coordinates. These are not reference breakpoints. A dot denotes unavailable information.

`unit` identifies a sequence model; use it with `source`. `aliases` lists collapsed IDs, including the representative. `frozen_unit` links to the baseline table. The mass, copy and segment columns are [baseline measurements](evidence.md). `child_target` and `source_target` count rescored target ALT and REF. `parent_alt_linked` includes target and flank-linked ALT. `unresolved_alt` includes all parental ALT-like molecules except those assigned better elsewhere (`other_better`); it overlaps the linked count. Do not sum these columns. `reason` describes competition evidence; `queue` and `decision` give the final disposition. Missing competition evidence is not proof that parents lack ALT.

## Development evaluation

The two CHM13 development panels share a pedigree. Their known-event sets each contain 12 events. Matching was performed after selection using child, source parent, chromosome, signed length and paired sequence context with 8 kb flanks allowing equivalent shifts. The same events and panels informed rule development.

| Panel | Baseline list | First pass | Separate conflicts | Matches using origin | Matches using assigned chromosome |
| --- | ---: | ---: | ---: | ---: | ---: |
| Trio | 2 | 13 | 1 | 9/12 | 10/12 |
| Four children combined | 17 | 15 | 3 | 10/12 | 11/12 |

One chromosome reassignment per panel accounts for the difference between the last two columns. The four-child list retains 14 baseline entries and adds one. Development replay used existing regional assemblies and discovery ledgers, rerunning family competition and review. It reproduced the first-pass and conflict lists. End-to-end software testing uses a synthetic trio with fixed assembly output.

These are retrospective overlaps, not estimates of precision or independent sensitivity. Unmatched candidates are not established false positives. In the trio, 10 of 13 selected candidates still had parental ALT-like molecules not explained by a better placement. Confirmation requires additional evidence.
