"""Command-line entry point for the frozen mereSV review stage."""
import argparse
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

from . import __version__
from .review import COPIES, OUTPUT, SEGMENTS, UNITS, combine
from .segments import aggregate


def read(path, required):
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        names = reader.fieldnames or []
        if len(set(names)) != len(names) or not set(required).issubset(names):
            raise ValueError(f"Invalid header in {path}. Required fields: {required}")
        for row in reader:
            if None in row or any(not row[k] or (row[k] == "." and k != "source")
                                  for k in required):
                raise ValueError(f"Missing or malformed data in {path} line {reader.line_num}")
            yield row


def write(path, columns, rows):
    with path.open("x", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, columns, delimiter="\t", lineterminator="\n",
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rebuild(args):
    rows = aggregate(list(read(args.units, UNITS)),
                     read(args.validated, "i sample mol left right state".split()),
                     read(args.molecules, "i sample zmw_hash allele state".split()),
                     read(args.flags, ["i", "parent_flags"]))
    write(args.out, ["i"] + SEGMENTS, list(rows))


def run(args):
    units = list(read(args.units, UNITS))
    records = combine(units, read(args.segments, ["i"] + SEGMENTS), read(args.copies, COPIES))
    chosen = [r for r in records if r["status"] == "REVIEW"]
    dest = args.out
    dest.mkdir(parents=True, exist_ok=False)
    write(dest/"review.tsv", OUTPUT, chosen)
    if args.audit:
        write(dest/"all_units.tsv", OUTPUT, records)
    summary = dict(version=__version__, units=len(units), selected=len(chosen),
                   evidence_combinations=Counter(r["evidence"] for r in chosen),
                   input_sha256={k: sha(getattr(args, k)) for k in ("units", "segments", "copies")},
                   review_sha256=sha(dest/"review.tsv"))
    (dest/"summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"Selected {len(chosen)} of {len(units)} units for review in {dest / 'review.tsv'}")


def main(argv=None):
    parser = argparse.ArgumentParser(prog="meresv", description=__doc__)
    parser.add_argument("--version", action="version", version=f"mereSV {__version__}")
    sub = parser.add_subparsers(required=True)
    seg = sub.add_parser("segments", help="Recount distinct molecules on each junction")
    for field in ("units", "validated", "molecules", "flags"):
        seg.add_argument("--" + field, type=Path, required=True)
    seg.add_argument("-o", "--out", type=Path, required=True, help="New segments TSV")
    seg.set_defaults(func=rebuild)
    review = sub.add_parser("review", help="Produce one deduplicated review list")
    review.add_argument("--units", required=True, type=Path, help="Full deduplicated evidence table")
    review.add_argument("--segments", required=True, type=Path, help="Junction molecule counts")
    review.add_argument("--copies", required=True, type=Path, help="Parental REF placements")
    review.add_argument("-o", "--out", required=True, type=Path, help="New output directory")
    review.add_argument("--audit", action="store_true", help="Also write excluded units for audit")
    review.set_defaults(func=run)
    args = parser.parse_args(argv)
    try:
        args.func(args)
    except (ValueError, OSError, csv.Error) as exc:
        parser.error(str(exc))
