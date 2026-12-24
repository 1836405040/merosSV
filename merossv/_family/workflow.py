"""Build a portable summary of per-copy and molecule evidence."""

import os
import sys
from pathlib import Path

from ..cli import sha256
from ..panel import validate_family
from . import cohort, contexts, priority
from .common import dump, load, tab

FIELDS = [
    "unit",
    "sample",
    "source",
    "origin",
    "chrom",
    "delta",
    "child_pos",
    "source_pos",
    "parents_alt",
    "recruitment",
    "child_alt",
    "child_ref",
    "parent_ref",
    "parent_alt",
    "other_alt",
    "child_anchor",
    "source_anchor",
    "child_target",
    "source_target",
    "child_ref_linked",
    "parent_alt_linked",
    "parent_alt_unique_both",
    "other_better",
    "other_close",
    "no_pair",
    "unresolved_alt",
    "queue",
    "reason",
]


def build(root, out, workers):
    status = load(root / "status.json")
    summary = load(root / "summary.json")
    cfg = load(root / "config.json")
    if (
        status["phase"] != "complete"
        or summary["mode"] not in ("bam", "panel")
        or summary["review_rule"] != "0.2.1"
    ):
        raise ValueError("Expected a complete, trusted BAM or panel run")
    if (
        summary["output_sha256"] != sha256(root / "review.tsv")
        or status["settings"]["config"] != cfg
    ):
        raise ValueError("Changed baseline review or configuration")
    if set(validate_family(cfg)) != set(cfg["assemblies"]):
        raise ValueError("Assembly keys must exactly match the family")
    frozen_rows = tab(root / "review.tsv")
    src = root / "native12_v15/native12_v11/ledger.tsv"
    if not src.exists() and not summary["empty_discovery"]:
        raise FileNotFoundError(src)
    lines, ctx = (
        contexts.generate(root, out, workers) if src.exists() and tab(src) else ({}, [])
    )
    old = {(lines[r["i"]][0], r["source"]): r["unit"] for r in frozen_rows}
    for r in frozen_rows:
        if lines[r["i"]][1] != r["source"]:
            raise ValueError("Inconsistent transmitting parent")
    if len(old) != len(frozen_rows):
        raise ValueError("Duplicate baseline allele pair")
    dump(
        out / "mapping.tsv",
        [{"line": i, "unit": u, "source": s} for i, (u, s) in lines.items()],
        ["line", "unit", "source"],
    )
    rows, placed = cohort.score(root, out, ctx, old, workers) if ctx else ([], [])
    keep = [
        r for r in rows if r["frozen"] or (r["child_alt"] >= 3 and r["parent_ref"] >= 2)
    ]
    data = priority.prioritize(keep, out / "chrom", placed) if keep else []
    dump(out / "support.tsv", [{k: r[k] for k in FIELDS} for r in data], FIELDS)
    print("Competition models:", len(data), flush=True)


if __name__ == "__main__":
    os.umask(0o077)
    if not __debug__:
        raise RuntimeError("Run without Python optimization")
    build(Path(sys.argv[1]), Path(sys.argv[2]), int(sys.argv[3]))
