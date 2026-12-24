"""Unlabelled review priority after trio copy competition. Never alters the upstream calls."""

from collections import Counter, defaultdict

from .common import tab


def chrom_support(d, rows):
    # A weak side is allowed for prioritization only, not for changing chromosome.
    # Retain a dominant chain on one side with no rival chromosome and a strong partner.
    from . import assign as joint_assign

    hits = defaultdict(list)
    for z in tab(d / "unique.tsv"):
        hits[z["contig_id"]].append(
            (int(z["x"]), z["chrom"], int(z["y"]), int(z["strand"]))
        )
    support = {}
    for z in tab(d / "assignment.tsv"):
        key = int(z["i"]), z["role"]
        if int(z["i"]) not in rows:
            continue
        c = rows[int(z["i"])]["chrom"]
        state = "STRONG" if z["anchor_chr"] == c else "UNKNOWN"
        if z["anchor_chr"] == ".":
            for direction in (1, -1):
                vals = [
                    v
                    for v in hits[z["contig_id"]]
                    if 150000 <= direction * (v[0] - int(z["pos"])) <= 20000000
                ]
                if not vals or any(t[1] != c for t in vals):
                    continue
                _label, _strand, n, span, _k, allbins, runner = joint_assign.chain(vals)
                if n >= 12 and span >= 1000000 and 2 * n > allbins and not runner:
                    state = "SUPPORT"
        if z["anchor_chr"] not in (".", c):
            state = "DISCORDANT"
        support[key] = state
    return support


def prioritize(rows, chrom, placements):
    anchors = defaultdict(dict)
    for x in tab(chrom / "assignment.tsv"):
        anchors[int(x["i"])][x["role"]] = x["anchor_chr"]
    for r in rows:
        a = anchors[r["idx"]]
        if a["A"] == a["R"] and a["A"] not in (".", "SPLIT"):
            r["chrom"] = a["A"]
    support = chrom_support(chrom, {r["idx"]: r for r in rows})
    reads = defaultdict(list)
    seen = set()
    for x in placements:
        key = x["idx"], x["sample"], x["zmw"]
        assert key not in seen
        seen.add(key)
        reads[x["idx"]].append(x)
    result = []
    for r in rows:
        ca = support[r["idx"], "A"]
        pa = support[r["idx"], "R"]
        alleles = reads[r["idx"]]

        def subset(w, v, alleles=alleles):
            return [x for x in alleles if x["role"] in w and x["allele"] == v]

        alt = subset(["child"], "ALT")
        ref = subset(["source"], "REF")
        risks = subset(["source", "other"], "ALT")
        assert [len(alt), len(ref), len(risks)] == [
            int(r["child_alt"]),
            int(r["parent_ref"]),
            int(r["parent_alt"]) + int(r["other_alt"]),
        ]

        def anchored(q):
            return sum(x["state"] == "TARGET" for x in q)

        def linked(q):
            return sum(x["state"] in ("TARGET", "FLANK_LINKED") for x in q)

        def bilateral(q):
            return sum(
                x["state"] in ("TARGET", "FLANK_LINKED")
                and min(int(x["unique_l"]), int(x["unique_r"])) >= 1
                for x in q
            )

        counts = Counter(x["state"] for x in risks)
        linked_alt = linked(risks)
        linked_ref = linked(subset(["child"], "REF"))
        reasons = []
        if anchored(alt) < 3:
            reasons.append("WEAK_CHILD")
        if anchored(ref) < 2:
            reasons.append("WEAK_PARENT")
        if linked_alt > anchored(ref):
            reasons.append("PARENT_ALT_DOMINANT")
        if linked_ref > anchored(alt):
            reasons.append("CHILD_REF_DOMINANT")
        mol_pass = not reasons
        strict = ca == pa == "STRONG"
        context_ok = "STRONG" in (ca, pa) and {ca, pa} <= {"STRONG", "SUPPORT"}
        if not context_ok:
            reasons.append("INCOMPLETE_CHROM")
        conflict = r["parents_alt"] != "."
        if conflict:
            reasons.append("PARENT_ASSEMBLY_ALT")
        result.append(
            dict(
                **r,
                child_anchor=ca,
                source_anchor=pa,
                child_target=anchored(alt),
                source_target=anchored(ref),
                child_ref_linked=linked_ref,
                parent_alt_linked=linked_alt,
                parent_alt_unique_both=bilateral(risks),
                other_better=counts["OTHER_BETTER"],
                other_close=counts["OTHER_CLOSE"],
                no_pair=counts["UNPLACED"],
                unresolved_alt=len(risks) - counts["OTHER_BETTER"],
                molecule_pass=int(mol_pass),
                chrom_strict=int(strict),
                chrom_pass=int(context_ok),
                queue="CONFLICT" if conflict else "DEFER" if reasons else "PRIORITY",
                reason=",".join(reasons) or ".",
            )
        )

    return result
