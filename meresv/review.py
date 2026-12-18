"""Frozen parallel review rules. One decision per pre-collapsed unit."""
import math
from collections import defaultdict

FLANK = 100_000
UNITS = ("unit i sample chrom delta source tier full_child full_ref full_min "
         "balanced_flank_bp alt_mass ref_mass replay_mass").split()
SEGMENTS = "seg_left seg_right seg_both seg_union seg_extra parent_flags".split()
COPIES = "i parent hap ctg pos left right".split()
OUTPUT = "status evidence unit sample chrom delta i source tier span alt_mass ref_mass replay_mass full_child full_ref min_copy_flank".split() + SEGMENTS + ["call"]


def number(value, cast=int):
    n = cast(value)
    if not math.isfinite(n) or n < 0:
        raise ValueError(f"Invalid nonnegative measurement {value}")
    return n


def index(rows, key):
    result = {}
    for r in rows:
        if r[key] in result:
            raise ValueError(f"Duplicate {key} {r[key]}")
        result[r[key]] = r
    return result


def decide(row, seg, placements):
    """Evaluate every path independently, including junctions on paired units."""
    alt, ref, replay = (number(row[k], float) for k in ("alt_mass", "ref_mass", "replay_mass"))
    child, copies = (number(row[k]) for k in ("full_child", "full_ref"))
    span = max(number(row["full_min"]), number(row["balanced_flank_bp"]))
    if any(key[0] != row["source"] for key in placements):
        raise ValueError(f"Wrong source parent for {row['i']}")
    if replay > ref:
        raise ValueError(f"Replay support exceeds REF support for {row['i']}")
    left, right, both, union, extra, flags = (number(seg[k]) for k in SEGMENTS)
    if both > min(left, right) or union != left + right - both or extra > union:
        raise ValueError(f"Inconsistent molecule counts for {row['i']}")
    paths = []
    if child == 1 and span >= FLANK and row["source"] != "." and not row["tier"].startswith("F"):
        if row["tier"] == "A_pair" and copies == 1 and alt >= 8 and replay >= 5:
            paths.append("PAIR")
        if (copies > 1 and alt >= 3 and replay >= 2 and
                len(placements) == copies and min(placements.values()) >= FLANK):
            paths.append("MULTI_REF")
        if (copies == 1 and alt >= 1 and ref >= 3 and min(left, right) >= 3
                and union >= 5 and extra >= 3 and flags == 0):
            paths.append("JUNCTION")
    return dict(row, **seg, status="REVIEW" if paths else "HOLD",
                evidence="+".join(paths) or ".", span=span,
                min_copy_flank=min(placements.values(), default="."), call="UNRESOLVED")


def combine(units, segments, copies):
    index(units, "unit")
    index(units, "i")
    evidence = index(segments, "i")
    matches = defaultdict(dict)
    for c in copies:
        key = c["parent"], c["hap"], c["ctg"], number(c["pos"])
        d = matches[c["i"]]
        if key in d:
            raise ValueError(f"Duplicate REF placement for {c['i']}")
        d[key] = min(number(c["left"]), number(c["right"]))
    result = []
    for r in units:
        if r["i"] not in evidence:
            raise ValueError(f"Missing segment record for {r['i']}")
        if r["tier"] not in {"A_pair", "B_child", "C_family", "D_other",
                            "E_not_reproduced", "F_shared_risk"}:
            raise ValueError(f"Unknown upstream tier {r['tier']}")
        seg = {k: evidence[r["i"]][k] for k in SEGMENTS}
        result.append(decide(r, seg, matches[r["i"]]))
    return sorted(result, key=lambda r: (r["sample"], r["chrom"], r["unit"]))
