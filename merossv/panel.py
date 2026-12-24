"""Define the discovery scope and build the sample-by-chromosome panel."""

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import re
import time

from .regional import assemble, load, metadata, recruit, save, sha

FLANK = 500_000


def scope(lengths, mask, chromosomes):
    """Merge terminal windows and flanked core intervals in reference order."""
    if not chromosomes or len(set(chromosomes)) != len(chromosomes):
        raise ValueError("Provide a nonempty list of distinct chromosomes")
    intervals = {}
    for c in chromosomes:
        if not re.fullmatch(r"[A-Za-z0-9_-]+", c) or c == "check" or c not in lengths:
            raise ValueError(f"Invalid reference chromosome {c}")
        size = lengths[c]
        intervals[c] = [(0, FLANK), (size - FLANK, size)]
    seen = set()
    for line in Path(mask).read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        c, a, b, *_ = line.split()
        if c in intervals:
            start, end = int(a), int(b)
            if not 0 <= start < end <= lengths[c]:
                raise ValueError(f"Invalid centromere interval {line}")
            intervals[c].append((max(0, start - FLANK), min(lengths[c], end + FLANK)))
            seen.add(c)
    if seen != set(chromosomes):
        raise ValueError(f"Missing core mask for {sorted(set(chromosomes) - seen)}")
    result = {}
    for c, spans in intervals.items():
        merged = []
        for start, end in sorted(spans):
            if merged and start <= merged[-1][2]:
                merged[-1][2] = max(merged[-1][2], end)
            else:
                merged.append([c, start, end])
        if len(merged) == 1:
            raise ValueError(f"Refusing whole chromosome scope for {c}")
        result[c] = merged
    return result


def validate_family(cfg):
    parents, kids = cfg["parents"], cfg["children"]
    people = parents + kids
    if len(parents) != 2 or not kids or len(set(people)) != len(people):
        raise ValueError(
            "Expected two distinct parents and at least one distinct child"
        )
    if any(not re.fullmatch(r"[A-Za-z0-9_-]+", s) for s in people):
        raise ValueError("Use letters, digits, underscores or hyphens in sample IDs")
    paths = []
    for s in people:
        pair = cfg["assemblies"][s]
        if len(pair) != 2:
            raise ValueError(f"Expected two full haplotype FASTAs for {s}")
        for fa in pair:
            path = Path(fa)
            if (
                not path.is_absolute()
                or not path.is_file()
                or not Path(fa + ".fai").is_file()
            ):
                raise ValueError(f"Expected indexed full FASTA at absolute path {path}")
            paths.append(path.resolve())
    if len(set(paths)) != len(paths):
        raise ValueError("Repeated full haplotype FASTA")
    return people


def plan(cfg, work):
    import pysam

    people = validate_family(cfg)
    paths = [cfg["reference"], cfg["core_bed"], cfg["hifiasm"]]
    paths += [cfg["bams"][s] for s in people] + [cfg["yak"][s] for s in cfg["parents"]]
    if any(not Path(p).is_absolute() or not Path(p).is_file() for p in paths):
        raise ValueError(
            "Use existing absolute paths for the reference, core BED, hifiasm, BAM and yak inputs"
        )
    if len(set(paths)) != len(paths):
        raise ValueError("Repeated input file")
    with pysam.FastaFile(cfg["reference"]) as ref:
        lengths = dict(zip(ref.references, ref.lengths))
    regions = scope(lengths, cfg["core_bed"], cfg["chromosomes"])
    for sample in people:
        with pysam.AlignmentFile(cfg["bams"][sample], "rb") as bam:
            if not bam.has_index() or not set(regions).issubset(bam.references):
                raise ValueError(f"Check the BAM index and chromosomes for {sample}")
            if any(bam.get_reference_length(c) != lengths[c] for c in regions):
                raise ValueError(f"Reference length mismatch for {sample}")
    paths += [f for s in people for f in cfg["assemblies"][s]]
    inputs = [metadata(p) for p in paths]
    snapshot = dict(
        regions=regions, people=people, inputs=inputs, mask_sha256=sha(cfg["core_bed"])
    )
    receipt = work / "plan.json"
    if receipt.exists() and load(receipt) != snapshot:
        raise ValueError("Panel inputs have changed. Use a new run directory")
    save(receipt, snapshot)
    (work / "targets.bed").write_text(
        "".join(f"{c}\t{a}\t{b}\n" for chrom in regions.values() for c, a, b in chrom)
    )
    return lengths, regions


def build_panel(cfg, work, lengths, regions):
    parents = cfg["parents"]
    children = cfg["children"]
    members = {
        s: dict(
            sample=s, bam=cfg["bams"][s], io_threads=min(4, cfg["threads_per_assembly"])
        )
        for s in parents + children
    }
    markers = [dict(path=cfg["yak"][s]) for s in parents]
    assembly_cfg = dict(cfg, father=members[parents[0]], mother=members[parents[1]])

    def task(job):
        chrom, sample = job
        receipt = None
        for stage in ("reads", "assemblies"):
            dest = work / "panel" / chrom / stage / sample
            dest.parent.mkdir(parents=True, exist_ok=True)
            if (dest / "complete.json").exists():
                prior = load(dest / "complete.json")
                assets = (
                    [prior["fastq"]]
                    if stage == "reads"
                    else [x["fasta"] for x in prior["haplotypes"]]
                )
                if any(metadata(a["path"], True) != a for a in assets):
                    raise ValueError(f"Changed panel output in {dest}")
                if (
                    stage == "assemblies"
                    and prior["input_fastq_sha256"] != receipt["fastq"]["sha256"]
                ):
                    raise ValueError(f"Stale assembly for {sample} {chrom}")
                receipt = prior
                continue
            if dest.exists():
                dest.rename(dest.with_name(f"{sample}.incomplete.{time.time_ns()}"))
            print(stage, chrom, sample, flush=True)
            if stage == "reads":
                receipt = recruit(members[sample], regions[chrom], dest, lengths)
            else:
                receipt = assemble(
                    assembly_cfg, members[sample], receipt, markers, dest
                )
        return job, receipt

    order = sorted(regions, key=lambda c: sum(b - a for _, a, b in regions[c]))
    jobs = [(c, s) for c in order for s in members]
    with ThreadPoolExecutor(cfg["parallel_assemblies"]) as pool:
        completed = dict(pool.map(task, jobs))
    for c in regions:
        manifest = {}
        for role, samples in [("parent", parents), ("child", children)]:
            manifest[role + "_haplotypes"] = [
                dict(sample=s, hap=x["hap"], fasta=x["fasta"]["path"])
                for s in samples
                for x in completed[c, s]["haplotypes"]
            ]
        save(work / "panel" / c / "discovery_manifest.json", manifest)
    save(
        work / "panel.json",
        dict(usable=list(regions), completed=len(completed), missing=[]),
    )
