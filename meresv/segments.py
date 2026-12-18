"""Count distinct child molecules after local sequence and copy competition."""
from collections import defaultdict

from .review import index, number


def aggregate(units, validated, molecules, flags):
    by_id = index(units, "i")
    conflicts = index(flags, "i")
    left, right, prior = (defaultdict(set) for _ in range(3))
    for row in validated:
        i = row["i"]
        if i not in by_id or row["state"] != "local":
            continue
        if row["sample"] != by_id[i]["sample"]:
            raise ValueError(f"Unexpected child in validated evidence for {i}")
        for key, side in (("left", left), ("right", right)):
            if row[key] not in {"0", "1"}:
                raise ValueError(f"Invalid side indicator for {i}")
            if row[key] == "1":
                side[i].add(row["mol"])
    for row in molecules:
        i = row["i"]
        if (i in by_id and row["sample"] == by_id[i]["sample"]
                and row["allele"] == "ALT" and row["state"] in {"SINGLE", "MULTI"}):
            prior[i].add(row["zmw_hash"])
    for i in sorted(by_id):
        if i not in conflicts:
            raise ValueError(f"Missing parent flags for {i}")
        lset, rset = left[i], right[i]
        union = lset | rset
        yield dict(i=i, seg_left=len(lset), seg_right=len(rset),
                   seg_both=len(lset & rset), seg_union=len(union),
                   seg_extra=len(union - prior[i]),
                   parent_flags=number(conflicts[i]["parent_flags"]))
