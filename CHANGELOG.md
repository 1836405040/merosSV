## v0.3.0

- Add `merossv run` for regional HiFi discovery, family scoring and one final review list. Support fresh runs, interrupted runs and replay from trusted BAM or panel baselines.
- Compare child and parent haplotypes, score molecules against competing copies and require concordant strong anchors to change chromosome assignments.
- Separate parental assembly conflicts and record deferred decisions, duplicate aliases and output checksums. All candidates remain unresolved.
- Retain v0.2.1 eligibility and columns for the prepared-evidence command.
- Protect existing outputs by default, add an explicit `--force` option, and write result tables atomically.
- Add optional JSON run summaries and clearer missing-input diagnostics.
- Expand CLI integration tests for reruns, overwrite protection and missing evidence directories.

## v0.2.1

- Rename the public repository and product to merosSV.
- Set the PyPI distribution name to meros-sv.
- Rename the Python import module and command to merossv.
- Retain the single integrated candidate table and frozen eligibility thresholds.

## v0.2.0

- Write one deduplicated review table from prepared evidence.
- Integrate molecule counting with final candidate review.
