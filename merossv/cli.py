"""Read a family evidence directory and write one candidate table."""
import argparse
import csv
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


def run(folder, output):
    units = list(read(folder / "primary.tsv", UNITS))
    copies = read(folder / "copies.tsv", COPIES)
    counts = folder / "segments.tsv"
    validated = folder / "validated.tsv"
    molecules = folder / "molecules.tsv"
    if validated.exists() or molecules.exists():
        # Recount in memory. Do not silently use cached counts for incomplete inputs.
        segments = aggregate(
            units, read(validated, "i sample mol left right state".split()),
            read(molecules, "i sample zmw_hash allele state".split()),
            read(counts, ["i", "parent_flags"]),
        )
    else:
        segments = read(counts, ["i"] + SEGMENTS)
    chosen = combine(units, segments, copies)
    output.parent.mkdir(parents=True, exist_ok=True)
    write(output, OUTPUT, chosen)
    print(f"Selected {len(chosen)} of {len(units)} units for review in {output}")


def main(argv=None):
    parser = argparse.ArgumentParser(prog="merossv", description=__doc__)
    parser.add_argument("--version", action="version", version=f"merosSV {__version__}")
    parser.add_argument("folder", type=Path, help="Directory of prepared family evidence")
    parser.add_argument("-o", "--out", type=Path, default=Path("review.tsv"),
                        help="New candidate table (default: review.tsv)")
    args = parser.parse_args(argv)
    try:
        run(args.folder, args.out)
    except (ValueError, OSError, csv.Error) as exc:
        parser.error(str(exc))
