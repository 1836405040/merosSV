"""Build regional HiFi family evidence and run the unified merosSV review."""

import argparse
import csv
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from . import __version__
from .cli import read, run, sha256, write
from .panel import build_panel, plan, validate_family
from .regional import load, save
from .review import COPIES, SEGMENTS, UNITS
from .segments import aggregate

STAGES = {
    10: "discover10 support10",
    11: "screen11 unified11 rank11",
    12: "family12 reads12 compete12 power12 conflict12 close12",
    13: "scan13 chain13 test13 summary13",
    14: "rank14",
    16: "short16:recruit short16:score compete16 rank16",
    17: "parent17 paths17 rank17",
    18: "bridge18 validate18 context18 segments19",
}
VALIDATED = "i sample mol left right state".split()
MOLECULES = "i sample zmw_hash allele state".split()
SOURCES = Path(__file__).with_name("_stages")
MODES = ("bam", "panel", "junctions", "reuse")


def stage_dir(root, number):
    if number < 15:
        root = root / "native12_v15"
    return root / f"native12_v{number}"


def export_evidence(root, folder, empty=False):
    """Normalize the five inputs and recount distinct junction molecules."""
    v16, v17, v18 = (stage_dir(root, n) for n in (16, 17, 18))
    sources = {
        "primary.tsv": (v17, UNITS),
        "copies.tsv": (v18, COPIES),
        "validated.tsv": (v18, VALIDATED),
        "molecules.tsv": (v16, MOLECULES),
        "segments.tsv": (v18, ["i", "parent_flags"]),
    }
    folder.mkdir()
    if empty:
        for name, (_, fields) in sources.items():
            write(
                folder / name,
                ["i"] + SEGMENTS if name == "segments.tsv" else fields,
                [],
            )
        return {}
    paths = {name: directory / name for name, (directory, _) in sources.items()}
    hashes = {name: sha256(p) for name, p in paths.items()}
    units = list(read(paths["primary.tsv"], UNITS))
    if not units:
        raise ValueError("No units in cached primary table")
    write(folder / "primary.tsv", UNITS, units)
    for key in ("copies.tsv", "validated.tsv", "molecules.tsv"):
        shutil.copyfile(paths[key], folder / key)
    counts = aggregate(
        units,
        read(folder / "validated.tsv", VALIDATED),
        read(folder / "molecules.tsv", MOLECULES),
        read(paths["segments.tsv"], ["i", "parent_flags"]),
    )
    write(folder / "segments.tsv", ["i"] + SEGMENTS, counts)
    return hashes


def prepare_workers(root, mode):
    """Keep compiled helpers and the exact worker snapshot private to a run."""
    dest = root / "workers"
    dest.mkdir(exist_ok=True)
    for src in SOURCES.iterdir():
        if src.suffix in (".cpp", ".py"):
            shutil.copyfile(src, dest / src.name)
    programs = (
        ["bridge"]
        if mode == "junctions"
        else ["blocks", "find", "probes", "markers", "bridge"]
    )
    for name in programs:
        subprocess.run(
            ["g++", "-std=c++17", "-O3", name + ".cpp", "-o", name, "-lz"],
            cwd=dest,
            check=True,
        )
    return dest


def attach(path, source):
    if not source.is_dir():
        raise FileNotFoundError(source)
    if path.is_symlink() and path.resolve() == source.resolve():
        return
    path.symlink_to(source.resolve(), target_is_directory=True)


def attach_panel(root, data, cfg):
    """Link only the regional inputs. All discovery outputs are private."""
    target = stage_dir(root, 15)
    target.mkdir(exist_ok=True)
    source = stage_dir(data, 15)
    available = load(source / "panel.json")["usable"]
    people = cfg["parents"] + cfg["children"]
    if not cfg["chromosomes"] or len(set(cfg["chromosomes"])) != len(cfg["chromosomes"]):
        raise ValueError("Expected a nonempty list of distinct panel chromosomes")
    for c in cfg["chromosomes"]:
        if c not in available or Path(c).name != c or c in ("", ".", ".."):
            raise ValueError(f"Missing panel chromosome {c}")
        d = source / "panel" / c
        manifest = load(d / "discovery_manifest.json")
        for group, members in (("parent", "parents"), ("child", "children")):
            rows = manifest[group + "_haplotypes"]
            expected = {(s, h) for s in cfg[members] for h in (1, 2)}
            if {(r["sample"], int(r["hap"])) for r in rows} != expected or len(
                rows
            ) != len(expected):
                raise ValueError(f"Incorrect {group} haplotypes for {c}")
            for row in rows:
                if not Path(row["fasta"]).is_file():
                    raise FileNotFoundError(row["fasta"])
        for s in people:
            path = d / "reads" / s / "reads.fastq.gz"
            if not path.is_file():
                raise FileNotFoundError(path)
    attach(target / "panel", source / "panel")
    save(target / "panel.json", dict(usable=cfg["chromosomes"]))


def execute(root, mode, data, cfg, status, checkpoint):
    if mode == "reuse":
        return data, False
    if not sys.platform.startswith("linux"):
        raise ValueError("Upstream computation requires Linux")
    import pysam, edlib, mappy  # Fail before starting an expensive assembly.

    if mode != "bam":
        validate_family(cfg)
    if mode == "junctions":
        models = stage_dir(data, 17)
        parent_files = {name: Path(path).resolve()
                        for path, name in load(models / "parent.json")["files"]}
        expected = {f"{s}.hap{h}": Path(cfg["assemblies"][s][h-1]).resolve()
                    for s in cfg["parents"] for h in (1, 2)}
        if parent_files != expected:
            raise ValueError("Cached parental FASTA files do not match the family")
        for row in read(models / "path_evidence.tsv", ["sample", "chrom", "i"]):
            if row["sample"] not in cfg["children"] or row["chrom"] not in cfg["chromosomes"]:
                raise ValueError("Cached path outside configured family or chromosomes")
        for n in (15, 16, 17):
            attach(stage_dir(root, n), stage_dir(data, n))
    elif mode == "panel":
        attach_panel(root, data, cfg)
    else:
        work = stage_dir(root, 15)
        work.mkdir(exist_ok=True)
        checkpoint("scope")
        lengths, regions = plan(cfg, work)

    checkpoint("compile")
    workers = prepare_workers(root, mode)
    if mode == "bam":
        checkpoint("panel")
        build_panel(cfg, work, lengths, regions)
    env = dict(
        os.environ,
        MEROSSV_CONFIG=str(root / "config.json"),
        PYTHONHASHSEED="0",
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
    )
    env.pop("PYTHONOPTIMIZE", None)
    for n, stages in STAGES.items():
        if mode == "junctions" and n != 18:
            continue
        cwd = stage_dir(root, n)
        cwd.mkdir(exist_ok=True)
        for key in stages.split():
            script, *args = key.split(":")
            if key not in status["completed"]:
                checkpoint(key)
                with (root / "upstream.log").open("a") as log:
                    print(f"\n[{key}]", file=log, flush=True)
                    subprocess.run(
                        [sys.executable, "-u", workers / (script + ".py"), *args],
                        cwd=cwd,
                        env=env,
                        stdout=log,
                        stderr=subprocess.STDOUT,
                        check=True,
                    )
                status["completed"].append(key)
                checkpoint(key)
            if key == "discover10" and not load(cwd / "discovery.json")["rows"]:
                return root, True
            if key == "screen11" and not load(cwd / "freeze.json")["group_n"]:
                return root, True
    return root, False


def run_upstream(out, *, mode="bam", config=None, data_root=None, resume=False):
    if mode not in MODES or (mode != "bam") != (data_root is not None):
        raise ValueError(
            "Provide --data-root only for panel, junctions and reuse modes"
        )
    if mode != "reuse" and not config:
        raise ValueError("Supply --config for upstream computation")
    cfg = load(config) if config else {}
    for name, default in [
        ("workers", 8),
        ("threads_per_assembly", 8),
        ("parallel_assemblies", 1),
        ("assembly_memory_gib", 100),
    ]:
        cfg.setdefault(name, default)
        if type(cfg[name]) is not int or cfg[name] < 1:
            raise ValueError(f"Invalid {name}")
    root = Path(out).resolve()
    data = Path(data_root).resolve() if data_root else None
    if data and (not data.is_dir() or data == root):
        raise ValueError("Expected a separate existing upstream data directory")
    sources = {
        p.name: sha256(p)
        for d in (SOURCES, SOURCES.parent)
        for p in d.iterdir()
        if p.suffix in (".cpp", ".py")
    }
    settings = dict(
        version=__version__,
        mode=mode,
        source_sha256=sources,
        data_root=str(data) if data else None,
        config=cfg,
    )
    if resume and not (root / "status.json").is_file():
        raise ValueError("No interrupted run to resume")
    root.mkdir(mode=0o700, parents=True, exist_ok=resume)
    with (root / "run.lock").open("a") as lock:
        if sys.platform.startswith("linux"):
            import fcntl

            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        state = root / "status.json"
        if resume:
            status = load(state)
            if status["settings"] != settings or status["phase"] == "complete":
                raise ValueError(
                    "Run complete or inputs/code changed. Use a new directory"
                )
        else:
            status = dict(settings=settings, completed=[])
        save(root / "config.json", cfg)

        def checkpoint(phase):
            status.update(phase=phase, error=None)
            save(state, status)

        try:
            checkpoint("prepare")
            source, empty = execute(root, mode, data, cfg, status, checkpoint)
            checkpoint("review")
            tmp = Path(tempfile.mkdtemp(dir=root, prefix="result-"))
            digest = export_evidence(source, tmp / "evidence", empty)
            chosen = run(
                tmp / "evidence", tmp / "review.tsv", summary=tmp / "summary.json"
            )
            summary = load(tmp / "summary.json")
            summary.update(
                review_rule="0.2.1",
                output=str(root / "review.tsv"),
                mode=mode,
                source_tables_sha256=digest,
                empty_discovery=empty,
            )
            save(tmp / "summary.json", summary)
            for name in ("evidence", "summary.json", "review.tsv"):
                path = root / name
                if path.exists():
                    if not resume:
                        raise FileExistsError(path)
                    path.rename(tmp / ("prior-" + name))
                (tmp / name).replace(path)
            if not any(tmp.iterdir()):
                tmp.rmdir()
            status["review_units"] = len(chosen)
            checkpoint("complete")
            return summary
        except BaseException as exc:
            status["error"] = str(exc) or type(exc).__name__
            save(state, status)
            raise


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=MODES, default="bam")
    parser.add_argument("--config", type=Path, help="Family and input JSON")
    parser.add_argument(
        "--data-root", type=Path, help="Trusted prior run for panel, junctions or reuse"
    )
    parser.add_argument(
        "--out", type=Path, required=True, help="New private run directory"
    )
    parser.add_argument(
        "--resume",
        action="store_true",
        help="Resume an interrupted run with identical settings",
    )
    args = parser.parse_args(argv)
    try:
        result = run_upstream(**vars(args))
    except (
        KeyError,
        ImportError,
        ValueError,
        RuntimeError,
        OSError,
        csv.Error,
        subprocess.CalledProcessError,
    ) as exc:
        parser.error(f"{exc}. Check {args.out}/status.json and upstream.log")
    print(f"Review table: {result['output']}")


if __name__ == "__main__":
    main()
