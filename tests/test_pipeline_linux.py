"""Optional Linux integration test with synthetic HiFi reads and fixed assemblies."""

import csv
import json
import os
from pathlib import Path
import random
import tempfile
import unittest

from merossv.pipeline import run_family


@unittest.skipUnless(
    os.environ.get("MEROSSV_INTEGRATION") == "1", "requires Linux upstream dependencies"
)
class Integration(unittest.TestCase):
    def test_synthetic_insertion(self):
        import pysam

        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            rng = random.Random(1729)

            def dna(n):
                return "".join(rng.choices("ACGT", k=n))

            def fasta(name, sequence):
                f = d / (name + ".fa")
                f.write_text(">contig\n" + sequence + "\n")
                pysam.faidx(str(f))
                return str(f)

            ref = dna(250000)
            alt = ref[:125000] + dna(100) + ref[125000:]
            people = {"father": ref, "mother": dna(250000), "child": alt}
            cfg = dict(
                parents=["father", "mother"],
                children=["child"],
                workers=2,
                reference=fasta("reference", dna(3000000)),
                chromosomes=["contig"],
                bams={},
                assemblies={},
                yak={},
                core_bed=str(d / "core.bed"),
                hifiasm=str(d / "assembly_fixture"),
            )
            (d / "core.bed").write_text("contig\t1400000\t1600000\n")
            # Only the assembler is a fixture. The tool recruits reads from indexed BAMs.
            fixture = d / "assembly_fixture"
            fixture.write_text("""#!/usr/bin/env python3
import sys
from pathlib import Path
dest = Path(sys.argv[sys.argv.index('-o')+1])
for h in (1,2):
    seq = (Path(__file__).parent/(dest.parent.name+str(h)+'.fa')).read_text().splitlines()[1]
    Path(str(dest)+f'.fixture.hap{h}.p_ctg.gfa').write_text('S\\tctg\\t'+seq+'\\n')
""")
            fixture.chmod(0o700)
            for sample, seq in people.items():
                cfg["assemblies"][sample] = [
                    fasta(sample + "1", seq),
                    fasta(sample + "2", dna(9500)),
                ]
                if sample in cfg["parents"]:
                    (d / (sample + ".yak")).touch()
                    cfg["yak"][sample] = str(d / (sample + ".yak"))
                bam = str(d / (sample + ".bam"))
                cfg["bams"][sample] = bam
                header = {
                    "HD": {"VN": "1.6"},
                    "SQ": [{"SN": "contig", "LN": 3000000}],
                    "RG": [{"ID": "rg", "SM": sample}],
                }
                with pysam.AlignmentFile(bam, "wb", header=header) as out:
                    for i in range(12):
                        a = pysam.AlignedSegment()
                        a.query_name = f"movie{sample}/{i}/ccs"
                        a.query_sequence = seq[117000 + i : 133000 + i]
                        a.query_qualities = pysam.qualitystring_to_array("I" * 16000)
                        a.reference_id = 0
                        a.reference_start = 1500000 + i
                        a.cigarstring = "16000M"
                        a.set_tag("RG", "rg")
                        out.write(a)
                pysam.index(bam)
            conf = d / "family.json"
            conf.write_text(json.dumps(cfg))
            try:
                family = run_family(d / "run", config=conf)
                summary = json.loads((d / "run/baseline/summary.json").read_text())
            except Exception:
                log = d / "run/baseline/upstream.log"
                if (d / "run/family.log").exists():
                    print((d / "run/family.log").read_text()[-2200:])
                if log.exists():
                    print(log.read_text()[-2200:])
                raise
            self.assertEqual(summary["input_units"], 1)
            with (d / "run/baseline/evidence/primary.tsv").open() as f:
                event = next(csv.DictReader(f, delimiter="\t"))
            self.assertEqual((event["delta"], event["source"]), ("100", "father"))
            self.assertEqual(summary["selected_units"], 1)
            # The unrelated synthetic reference has no distal anchors.
            self.assertEqual(family["queue_counts"], {"RESERVE": 1})
            with (d / "run/reserve.tsv").open() as f:
                (row,) = csv.DictReader(f, delimiter="\t")
            self.assertEqual(row["decision"], "LIMITED_ANCHORS")
            self.assertEqual(row["child_target"], "12")
            self.assertEqual(row["source_target"], "12")
            replay = run_family(d / "replay", from_run=d / "run/baseline")
            self.assertEqual(family["files_sha256"], replay["files_sha256"])
