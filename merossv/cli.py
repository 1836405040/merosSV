"""Read a family evidence directory and write one candidate table."""
import argparse
import csv
import hashlib
import json
import os
import sys
from pathlib import Path
import tempfile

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


def write(path, columns, rows, *, force=False):
    """Write TSV atomically, refusing accidental replacement by default."""
    path = Path(path)
    if path.exists() and not force:
        raise FileExistsError(f"Output already exists: {path}. Use --force to replace it")
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp",
                                     dir=path.parent, text=True)
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, columns, delimiter="\t", lineterminator="\n",
                                    extrasaction="ignore")
            writer.writeheader()
            writer.writerows(rows)
            f.flush()
            os.fsync(f.fileno())
        os.replace(temporary, path)
    except BaseException:
        try:
            os.unlink(temporary)
        except FileNotFoundError:
            pass
        raise


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def run(folder, output, *, force=False, summary=None):
    folder = Path(folder)
    output = Path(output)
    summary = Path(summary) if summary is not None else None
    if summary is not None and summary.resolve() == output.resolve():
        raise ValueError("Summary path and candidate output path must differ")
    for path, label in ((output, "Output"), (summary, "Summary")):
        if path is not None and path.exists() and not force:
            raise FileExistsError(
                f"{label} already exists: {path}. Use --force to replace it")
    required_files = ("primary.tsv", "segments.tsv", "copies.tsv")
    missing = [name for name in required_files if not (folder / name).is_file()]
    if missing:
        raise FileNotFoundError(
            f"Evidence directory is missing required file(s): {', '.join(missing)}")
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
    write(output, OUTPUT, chosen, force=force)
    if summary is not None:
        input_paths = [folder / name for name in required_files]
        input_paths.extend(folder / name for name in ("validated.tsv", "molecules.tsv")
                           if (folder / name).is_file())
        payload = {
            "software": "merosSV",
            "version": __version__,
            "input_units": len(units),
            "selected_units": len(chosen),
            "status_counts": {"REVIEW": len(chosen)},
            "call_counts": {"UNRESOLVED": len(chosen)},
            "inputs_sha256": {p.name: sha256(p) for p in input_paths},
            "output": str(Path(output)),
            "output_sha256": sha256(output),
        }
        summary.parent.mkdir(parents=True, exist_ok=True)
        fd, temporary = tempfile.mkstemp(prefix=f".{summary.name}.", suffix=".tmp",
                                         dir=summary.parent, text=True)
        try:
            with os.fdopen(fd, "w", encoding="utf-8", newline="\n") as f:
                json.dump(payload, f, ensure_ascii=False, indent=2)
                f.write("\n")
                f.flush()
                os.fsync(f.fileno())
            os.replace(temporary, summary)
        except BaseException:
            try:
                os.unlink(temporary)
            except FileNotFoundError:
                pass
            raise
    print(f"Selected {len(chosen)} of {len(units)} units for review in {output}")
    return chosen


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv[:1] == ["run"]:
        from .pipeline import main as pipeline
        return pipeline(argv[1:])
    parser = argparse.ArgumentParser(prog="merossv", description=__doc__,
        epilog="For unified HiFi family review use: merossv run --help")
    parser.add_argument("--version", action="version", version=f"merosSV {__version__}")
    parser.add_argument("folder", type=Path, help="Directory of prepared family evidence")
    parser.add_argument("-o", "--out", type=Path, default=Path("review.tsv"),
                        help="New candidate table (default: review.tsv)")
    parser.add_argument("--summary", type=Path,
                        help="Write a JSON run summary to this path")
    parser.add_argument("--force", action="store_true",
                        help="Replace existing output and summary files")
    args = parser.parse_args(argv)
    try:
        run(args.folder, args.out, force=args.force, summary=args.summary)
    except (ValueError, OSError, csv.Error) as exc:
        parser.error(str(exc))
