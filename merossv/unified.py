"""Frozen 0.3.0 family review: integrate regional evidence and copy competition."""

from collections import Counter

from . import __version__
from .cli import read, sha256, write
from .regional import load, save

COLUMNS = [
    "unit",
    "sample",
    "origin",
    "chrom",
    "delta",
    "source",
    "call",
    "queue",
    "decision",
    "evidence",
    "child_anchor",
    "source_anchor",
    "child_target",
    "source_target",
    "parent_alt_linked",
    "other_better",
    "unresolved_alt",
    "frozen_unit",
    "alt_mass",
    "ref_mass",
    "replay_mass",
    "full_ref",
    "min_copy_flank",
    "seg_left",
    "seg_right",
    "seg_union",
    "seg_extra",
    "child_pos",
    "source_pos",
    "aliases",
    "reason",
]


def group(r, frozen):
    if r.get("parents_alt", ".") != "." or r.get("queue") == "CONFLICT":
        return "CONFLICT"
    if r.get("queue") == "PRIORITY":
        return "COMPETITION"
    if not frozen:
        return "DEFER"
    if int(frozen["full_ref"]) > 1:
        return "MULTICOPY"
    if (
        int(frozen["seg_union"]) >= 5
        and int(frozen["seg_extra"]) >= 3
        and min(int(frozen["seg_left"]), int(frozen["seg_right"])) >= 3
        and int(frozen["parent_flags"]) == 0
        and float(frozen["ref_mass"]) >= 3
    ):
        return "SEGMENT"
    return "FROZEN_MOLECULE"


def decide(row, paired):
    # Legacy split and multicopy paths were already evaluated with their own evidence.
    if row["evidence"] == "CONFLICT":
        return "CONFLICT", "PARENT_ASSEMBLY"
    if row["frozen_unit"] != ".":
        if row["evidence"] in ("SEGMENT", "MULTICOPY"):
            return "REVIEW", row["evidence"]
        a, b = row["child_anchor"], row["source_anchor"]
        if {a, b} <= {"SUPPORT", "STRONG"}:
            return "REVIEW", "FROZEN_ANCHORED"
        if (
            "STRONG" in (a, b)
            and "DISCORDANT" not in (a, b)
            and min(int(row["seg_left"]), int(row["seg_right"])) >= 3
        ):
            return "REVIEW", "FROZEN_JUNCTIONS"
        return "RESERVE", "LIMITED_ANCHORS"
    if row["evidence"] != "COMPETITION":
        return "DEFER", "NOT_PRIORITY"
    if paired:
        return "RESERVE", "FAILED_FROZEN_PAIR"
    if int(row["unresolved_alt"]) >= int(row["child_target"]):
        return "RESERVE", "PARENT_NOT_LOWER"

    return "REVIEW", "RECRUITED"


def nested(a, b):
    """Merge only paired nested intervals within one child's physical copy."""
    if any(a[t] != b[t] for t in ("sample", "source", "chrom", "delta")):
        return False
    for field in ("child_pos", "source_pos"):
        if "." in (a[field], b[field]):
            return False
        h, c, x, y, _ = a[field].split(":")
        g, k, p, q, _ = b[field].split(":")
        if (h, c) != (g, k) or not (
            int(x) <= int(p) <= int(q) <= int(y) or int(p) <= int(x) <= int(y) <= int(q)
        ):
            return False
    return True


def classify(models, frozen, paired):
    """A frozen call can survive an unscorable full-span model. Keep risks visible."""
    data = {}
    for m in models:
        key = m["unit"], m["source"]
        if key in data:
            raise ValueError("Duplicate allele/source pair")
        data[key] = m
    for key, f in frozen.items():
        data.setdefault(
            key,
            {
                "unit": key[0],
                "sample": f["sample"],
                "source": f["source"],
                "origin": f["chrom"],
                "chrom": f["chrom"],
                "delta": f["delta"],
                "reason": "NO_UNIQUE_PAIR",
            },
        )
    selected = []
    for key, m in sorted(data.items(), key=lambda item: item[0] not in frozen):
        f = frozen.get(key)
        if f and any(f[t] != m[t] for t in ("sample", "delta", "source")):
            raise ValueError("Frozen evidence does not match the scored model")
        evidence = group(m, f)
        row = {k: m.get(k, ".") for k in COLUMNS}
        if f:
            for k in [
                "alt_mass",
                "ref_mass",
                "replay_mass",
                "full_ref",
                "min_copy_flank",
                "seg_left",
                "seg_right",
                "seg_union",
                "seg_extra",
            ]:
                row[k] = f[k]
            row["frozen_unit"] = f["unit"]
        row.update(call="UNRESOLVED", evidence=evidence, aliases=m["unit"])
        row["queue"], row["decision"] = decide(row, key in paired)
        selected.append(row)
    result = []
    order = {"CONFLICT": 0, "REVIEW": 1, "RESERVE": 2, "DEFER": 3}
    for r in sorted(
        selected, key=lambda x: (order[x["queue"]], x["frozen_unit"] == ".", x["unit"])
    ):
        alias = next((q for q in result if nested(q, r)), None)
        if alias:
            alias["aliases"] += "," + r["unit"]
        else:
            result.append(r)
    return sorted(
        result, key=lambda x: (x["sample"], x["chrom"], x["unit"], x["source"])
    )


def finalize(root, work, dest):
    mapping = {
        r["line"]: (r["unit"], r["source"])
        for r in read(work / "mapping.tsv", ["line", "unit", "source"])
    }
    old = list(
        read(root / "review.tsv", ["unit", "i", "sample", "chrom", "delta", "source"])
    )
    frozen = {mapping[r["i"]]: r for r in old}
    if len(frozen) != len(old):
        raise ValueError("Duplicate frozen unit")
    primary = root / "native12_v17/primary.tsv"
    paired = set()
    if not load(root / "summary.json")["empty_discovery"]:
        paired = {
            mapping[i]
            for r in read(primary, ["tier", "members"])
            if r["tier"] == "A_pair"
            for i in r["members"].split(",")
        }
    models = read(
        work / "support.tsv",
        ["unit", "sample", "source", "queue", "delta", "origin", "chrom"],
    )
    result = classify(models, frozen, paired)
    digests = {}
    for name in ("audit", "conflict", "reserve", "review"):
        path = dest / (name + ".tsv")
        write(
            path,
            COLUMNS,
            [x for x in result if name == "audit" or x["queue"] == name.upper()],
        )
        digests[path.name] = sha256(path)
    counts = Counter(r["queue"] for r in result)
    summary = {
        "software": "merosSV",
        "version": __version__,
        "review_rule": "0.3.0",
        "baseline_units": len(old),
        "local_pairs": len(set(mapping.values())),
        "selected_units": counts["REVIEW"],
        "queue_counts": counts,
        "output_sha256": digests["review.tsv"],
        "files_sha256": digests,
        "inputs_sha256": {
            p.name: sha256(p)
            for p in (root / "review.tsv", work / "mapping.tsv", work / "support.tsv")
        },
    }
    save(dest / "summary.json", summary)
    return summary
