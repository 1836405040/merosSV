"""Run regional HiFi discovery and produce a single family review list on Linux."""

import argparse
import csv
import os
import subprocess
import sys
import tempfile
from pathlib import Path

from . import __version__
from .cli import sha256
from .regional import load, save
from .unified import finalize
from .upstream import run_upstream


def run_family(out, *, config=None, from_run=None, workers=None, resume=False):
    if not sys.platform.startswith("linux"):
        raise ValueError("merossv run requires Linux")
    import fcntl

    if bool(config) == bool(from_run):
        raise ValueError("Provide exactly one of --config and --from-run")
    out = Path(out).resolve()
    baseline = Path(from_run).resolve() if from_run else out / "baseline"
    settings_file = Path(config) if config else baseline / "config.json"
    cfg = load(settings_file)
    if workers is None:
        workers = cfg.get("workers", 8)
    if type(workers) is not int or workers < 1:
        raise ValueError("Expected a positive worker count")
    settings = {
        "version": __version__,
        "baseline": str(baseline),
        "from_run": bool(from_run),
        "config_sha256": sha256(settings_file),
        "workers": workers,
    }
    state = out / "status.json"
    if resume and not state.exists():
        raise ValueError("No interrupted family run to resume")
    out.mkdir(mode=0o700, parents=True, exist_ok=resume)
    with (out / "family.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if resume:
            prev = load(state)
            if prev["phase"] == "complete" or prev["settings"] != settings:
                raise ValueError(
                    "Run complete or inputs changed; choose a new output directory"
                )

        def phase(name, error=None):
            save(state, {"phase": name, "settings": settings, "error": error})

        try:
            phase("baseline")
            if config:
                prior = baseline / "status.json"
                if not prior.exists() or load(prior)["phase"] != "complete":
                    run_upstream(baseline, config=config, resume=prior.exists())
            phase("competition")
            work = Path(tempfile.mkdtemp(prefix="family-", dir=out))
            with (out / "family.log").open("a") as log:
                print(f"Family competition in {work.name}", file=log, flush=True)
                subprocess.run(
                    [
                        sys.executable,
                        "-u",
                        "-m",
                        "merossv._family.workflow",
                        str(baseline),
                        str(work),
                        str(workers),
                    ],
                    stdout=log,
                    stderr=subprocess.STDOUT,
                    env=dict(
                        os.environ,
                        PYTHONOPTIMIZE="",
                        OPENBLAS_NUM_THREADS="1",
                        OMP_NUM_THREADS="1",
                    ),
                    check=True,
                )
            phase("review")
            staging = work / "output"
            staging.mkdir()
            summary = finalize(baseline, work, staging)
            summary["work"] = work.name
            save(staging / "summary.json", summary)
            for file in [
                "audit.tsv",
                "conflict.tsv",
                "reserve.tsv",
                "review.tsv",
                "summary.json",
            ]:
                (staging / file).replace(out / file)
            phase("complete")
            return summary
        except Exception as exc:
            phase("failed", str(exc))
            raise


def main(argv=None):
    p = argparse.ArgumentParser(prog="merossv run", description=__doc__)
    inputs = p.add_mutually_exclusive_group(required=True)
    inputs.add_argument(
        "--config", type=Path, help="HiFi family JSON for discovery from BAMs"
    )
    inputs.add_argument(
        "--from-run",
        type=Path,
        help="Trusted complete merossv-upstream BAM or panel directory",
    )
    p.add_argument(
        "--out", type=Path, required=True, help="New private output directory"
    )
    p.add_argument(
        "--workers",
        type=int,
        help="Parallelism for family reanalysis (default: config workers)",
    )
    p.add_argument(
        "--resume",
        action="store_true",
        help="Reuse a completed baseline and restart interrupted competition",
    )
    args = p.parse_args(argv)
    try:
        result = run_family(**vars(args))
    except (
        ImportError,
        ValueError,
        KeyError,
        OSError,
        RuntimeError,
        subprocess.CalledProcessError,
        csv.Error,
    ) as exc:
        p.error(f"{exc}. Inspect {args.out}/status.json and logs.")
    print(
        f"{result['selected_units']} unresolved candidates: {args.out / 'review.tsv'}"
    )
