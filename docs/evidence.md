# Input contract for v0.2.1

Use UTF-8 tab-separated files with headers. All inputs must describe the same run. Extra columns are ignored. The unit ID links the output back to upstream assemblies and breakpoints. A chromosome label alone cannot resolve a repeat copy.

## Preparing the units

Supply the complete family panel after collapsing redundant representations. The research workflow screens regional child and parent assemblies for insertions and deletions of 50–100,000 bp. It tests whole reads against REF, ALT and competing copies, and compares the local context with full assemblies. Those analyses are prerequisites for the evidence in these tables.

[primary.tsv](../tests/demo/primary.tsv) contains one row per distinct review unit. Both `unit` and its representative model `i` must be unique.

| Column | Meaning |
|---|---|
| unit, i | Stable review ID and representative model ID |
| sample, chrom, delta | Child, recruitment chromosome and signed change in bp. Positive indicates insertion |
| source | Inferred source parent. A dot means unassigned and the row is held |
| tier | Upstream evidence tier described below |
| full_child, full_ref | Numbers of full-assembly placements for child ALT and source-parent REF |
| full_min, balanced_flank_bp | Shorter of the two matching flanks in the full and local assembly comparisons, respectively, in bp |
| alt_mass, ref_mass | Child ALT and source-parent REF effective support after competition, with support divided by the corresponding local placement count |
| replay_mass | Effective source-parent REF support that recovers ALT after in silico implantation, using the same REF denominator |

The upstream tiers are `F_shared_risk` for evidence of sharing or unresolved parental signal, `E_not_reproduced` for absent child assembly support, `A_pair` for unique child and REF placements with ALT mass ≥3 and positive replay, `B_child` for other ALT mass ≥3, `C_family` for remaining unique placements with sibling REF evidence and `D_other` otherwise. The upstream pipeline applies these categories in the listed order. In particular, the shared-risk flag relies on family evidence absent from the minimal review table. Do not substitute an assumed negative when parental evidence is missing.

## Placement and junction evidence

[copies.tsv](../tests/demo/copies.tsv) lists each source-parent REF placement for models with multiple possible copies. Columns are `i parent hap ctg pos left right`. Positions are zero-based assembly offsets. Flanks are lengths in bp. A missing copy blocks multi-copy support. Supply a header-only file if no model has multiple REF placements.

[segments.tsv](../tests/demo/segments.tsv) requires a row for every representative model. Left and right sets contain distinct child molecules that link ALT-specific sequence to a flanking marker and pass read competition. Use the same movie/ZMW identifiers across all sets.

| Column | Meaning |
|---|---|
| i | Representative model ID |
| seg_left, seg_right | Left and right support sizes |
| seg_both, seg_union | Intersection and union sizes |
| seg_extra | Size of the union after removing all molecules already counted as child ALT |
| parent_flags | Number of flagged parental marker signals. Zero requires a completed parental screen |

Place primary.tsv, copies.tsv and segments.tsv together. When validated.tsv and molecules.tsv are also present, merosSV recomputes all segment counts in memory using only the ID and parental flags from segments.tsv. Supply both molecule files together. With neither file present the program reads the completed segment counts.

- `validated.tsv` requires `i sample mol left right state`. Use 0 or 1 for the two sides. Only child molecules with state `local` contribute.
- `molecules.tsv` requires `i sample zmw_hash allele state`. Existing child ALT molecules in states `SINGLE` or `MULTI` are removed when counting extra support. The values of `zmw_hash` and `mol` must share an identifier scheme.
- The parental flag count in segments.tsv comes from the earlier screen for parental core and flank marker pairs.

A junction can be supported by different molecules at each end. The count does not imply physical phasing across the entire event. Multi-copy support leaves the transmitted copy uncertain. Effective replay mass is a count and cannot be interpreted as a parental detection probability.

## Eligibility

The program requires a source parent, one full child placement, no shared-risk flag and a shorter matching flank of at least 100 kb in either assembly comparison. With a single parental REF placement, paired support qualifies at effective ALT mass ≥8 and replay mass ≥5 in the paired tier. Junction evidence can also establish eligibility when ALT mass is ≥1, REF mass is ≥3, both sides have ≥3 molecules, the union contains ≥5 molecules including ≥3 additional to the existing ALT set, and parental flags are zero. When several parental REF placements exist, each must be accounted for with at least 100 kb per flank, ALT mass ≥3 and replay mass ≥2.

The final table contains the identifiers, molecular measurements, span and copy counts for each retained unit. The status is REVIEW and the inheritance call is UNRESOLVED. Input tiers are used only in the eligibility check.
