"""Regional HiFi recruitment and phased assembly."""

import json, hashlib, time, gzip, subprocess
from pathlib import Path


def save(path, value):
    path = Path(path)
    temp = path.with_suffix(path.suffix + ".tmp")
    temp.write_text(
        json.dumps(value, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    temp.replace(path)


def load(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(8 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def metadata(path, hash_content=False):
    path = Path(path).resolve()
    stat = path.stat()
    result = dict(path=str(path), bytes=stat.st_size, mtime_ns=stat.st_mtime_ns)
    if hash_content:
        result["sha256"] = sha(path)
        after = path.stat()
        if (stat.st_size, stat.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
            raise ValueError("Input changed while hashing: " + str(path))
    else:
        result["checksum_policy"] = "metadata_only_not_full_file_hash"
    return result


def recruit(member, regions, output, reference_lengths):
    import pysam

    output.mkdir()
    started = time.monotonic()
    source = metadata(member["bam"])
    sequences, missing = {}, set()
    count = 0
    with pysam.AlignmentFile(
        member["bam"], "rb", threads=member.get("io_threads", 4)
    ) as bam:
        if not bam.has_index():
            raise ValueError("Indexed BAM required")
        sms = {
            rg.get("SM") for rg in bam.header.to_dict().get("RG", []) if rg.get("SM")
        }
        if sms != {member["sample"]}:
            raise ValueError("BAM sample identity mismatch")
        if any(
            reference_lengths.get(chrom) != size
            for chrom, size in zip(bam.references, bam.lengths)
        ):
            raise ValueError("BAM/reference lengths differ")
        for chrom, start, end in regions:
            for read in bam.fetch(chrom, start, end):
                count += 1
                if (
                    any(op == 5 for op, size in (read.cigartuples or []))
                    or not read.query_sequence
                ):
                    missing.add(read.query_name)
                    continue
                sequence = read.get_forward_sequence().upper()
                quality = read.get_forward_qualities()
                if quality is None or len(sequence) != len(quality):
                    missing.add(read.query_name)
                    continue
                record = (sequence, "".join(chr(value + 33) for value in quality))
                if (
                    read.query_name in sequences
                    and sequences[read.query_name][0] != sequence
                ):
                    raise ValueError(
                        "Conflicting complete sequences for " + read.query_name
                    )
                sequences.setdefault(read.query_name, record)
                if count % 50000 == 0:
                    save(
                        output / "progress.json",
                        dict(
                            stage="REGION_RECRUITMENT",
                            records=count,
                            complete_reads=len(sequences),
                            seconds=time.monotonic() - started,
                        ),
                    )
    if not sequences:
        raise ValueError("No full HiFi records in selected region")
    fastq = output / "reads.fastq.gz"
    with gzip.open(fastq, "wt", compresslevel=1, encoding="ascii") as handle:
        for name in sorted(sequences):
            sequence, quality = sequences[name]
            handle.write("@" + name + "\n" + sequence + "\n+\n" + quality + "\n")
    missing.difference_update(sequences)
    (output / "missing_complete_names.txt").write_text(
        "".join(name + "\n" for name in sorted(missing))
    )
    if source != metadata(member["bam"]):
        raise ValueError("Input BAM metadata changed")
    result = dict(
        sample=member["sample"],
        source_bam=source,
        regions=regions,
        reads=len(sequences),
        zmws=len({"/".join(name.split("/")[:2]) for name in sequences}),
        bases=sum(len(sequence) for sequence, quality in sequences.values()),
        records_examined=count,
        unresolved_complete_reads=len(missing),
        fastq=metadata(fastq, True),
        seconds=time.monotonic() - started,
        truth_used=False,
        mapq_hp_or_event_length_filter=False,
        scope="all complete records mapped into general annotated region plus fixed flank",
        full_raw_bam_scanned=False,
        unmapped_or_misplaced_read_recovery_complete=False,
    )
    save(output / "complete.json", result)
    return result


def export_haplotypes(directory, sample):
    import pysam

    exports = []
    for hap in (1, 2):
        files = sorted(directory.glob(f"asm.*hap{hap}.p_ctg.gfa"))
        if len(files) != 1:
            raise ValueError(
                f"Expected one hap{hap} GFA in {directory}, found {len(files)}"
            )
        fasta = directory / f"hap{hap}.fa"
        count, bases = 0, 0
        with files[0].open() as source, fasta.open("x") as target:
            for line in source:
                columns = line.rstrip().split("\t")
                if columns[0] != "S" or columns[2] == "*":
                    continue
                name = sample + ".hap" + str(hap) + "." + columns[1]
                target.write(">" + name + "\n" + columns[2] + "\n")
                count += 1
                bases += len(columns[2])
        if count == 0:
            raise ValueError(
                "Empty phased assembly; retain failure rather than substitute published sequence"
            )
        pysam.faidx(str(fasta))
        exports.append(
            dict(
                hap=hap,
                fasta=metadata(fasta, True),
                source_gfa=metadata(files[0], True),
                contigs=count,
                bases=bases,
            )
        )
    return exports


def assembly_command(config, member, read_receipt, markers, output):
    output = Path(output)
    child = member["sample"] not in (
        config["father"]["sample"],
        config["mother"]["sample"],
    )
    command = [
        config["hifiasm"],
        "-t",
        str(config.get("threads_per_assembly", 48)),
        "-f",
        "0",
    ]
    if child:
        command += ["-l", "1", "-1", markers[0]["path"], "-2", markers[1]["path"]]
    else:
        command += ["-D", "10", "-N", "200"]
    command += ["-o", str(output / "asm"), read_receipt["fastq"]["path"]]
    return command


def process_identity(pid):
    """Return Linux identity while alive; tolerate a fast command's exit."""
    try:
        stat = Path(f"/proc/{pid}/stat").read_text().rsplit(")", 1)[1].split()
        command = Path(f"/proc/{pid}/cmdline").read_bytes().split(b"\0")
        return dict(
            start_ticks=stat[19],
            process_state=stat[0],
            argv=[part.decode() for part in command if part],
        )
    except FileNotFoundError:
        return None


def assemble(config, member, read_receipt, markers, output):
    output.mkdir()
    started = time.monotonic()
    child = member["sample"] not in (
        config["father"]["sample"],
        config["mother"]["sample"],
    )
    command = assembly_command(config, member, read_receipt, markers, output)
    save(
        output / "command.json",
        dict(
            argv=command,
            child_sequence_from_parents=False,
            input_fastq=read_receipt["fastq"],
            arm="trio" if child else "repeat",
            truth_used=False,
        ),
    )
    memory = int(config.get("assembly_memory_gib", 180)) * (1 << 30)
    with (output / "assembler.log").open("xb") as log:
        process = subprocess.Popen(
            ["/usr/bin/prlimit", "--as=" + str(memory), "--", *command],
            stdout=log,
            stderr=subprocess.STDOUT,
        )
        identity = process_identity(process.pid)
        save(
            output / "process.json",
            dict(
                pid=process.pid,
                command=command,
                time=time.strftime("%Y-%m-%dT%H:%M:%S%z"),
                start_ticks=identity["start_ticks"] if identity else None,
            ),
        )
        code = process.wait()
    if code or any(
        line.startswith("[ERROR]")
        for line in (output / "assembler.log").read_text().splitlines()
    ):
        raise ValueError(
            "hifiasm failed for "
            + member["sample"]
            + "; see "
            + str(output / "assembler.log")
        )
    result = dict(
        sample=member["sample"],
        haplotypes=export_haplotypes(output, member["sample"]),
        seconds=time.monotonic() - started,
        truth_used=False,
        input_fastq_sha256=read_receipt["fastq"]["sha256"],
    )
    save(output / "complete.json", result)
    return result
