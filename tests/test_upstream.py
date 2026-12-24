import json
from pathlib import Path
import shutil
import tempfile
import unittest

from merossv.cli import run
from merossv.panel import scope, validate_family
from merossv.upstream import export_evidence, run_upstream, stage_dir


class UpstreamTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.mask = self.root / "core.bed"

    def test_scope_merges_and_clips(self):
        self.mask.write_text("chr1\t600000\t1000000\nchr1\t900000\t1100000\n")
        self.assertEqual(scope({"chr1": 5000000}, self.mask, ["chr1"]),
                         {"chr1": [["chr1", 0, 1600000], ["chr1", 4500000, 5000000]]})

    def test_scope_requires_core_and_excludes_whole_chromosomes(self):
        self.mask.write_text("chr1\t600000\t1000000\n")
        with self.assertRaisesRegex(ValueError, "whole chromosome"):
            scope({"chr1": 1800000}, self.mask, ["chr1"])
        with self.assertRaisesRegex(ValueError, "Missing core"):
            scope({"chr2": 3000000}, self.mask, ["chr2"])

    def test_family_members_distinct(self):
        with self.assertRaisesRegex(ValueError, "distinct"):
            validate_family({"parents": ["p", "m"], "children": ["m"]})

    def test_empty_run_is_reviewable(self):
        folder = self.root / "evidence"
        export_evidence(self.root, folder, empty=True)
        self.assertEqual(run(folder, self.root / "review.tsv"), [])

    def test_reuse_and_restart(self):
        demo = Path(__file__).parent / "demo"
        data, out = self.root / "data", self.root / "out"
        a, b, c = [stage_dir(data, n) for n in (16, 17, 18)]
        for folder in (a, b, c):
            folder.mkdir(parents=True)
        for name, folder in (("primary.tsv", b), ("copies.tsv", c), ("segments.tsv", c)):
            shutil.copyfile(demo / name, folder / name)
        (a / "molecules.tsv").write_text("i\tsample\tzmw_hash\tallele\tstate\n")
        with self.assertRaises(FileNotFoundError):
            run_upstream(out, mode="reuse", data_root=data)
        self.assertFalse((out / "review.tsv").exists())
        (c / "validated.tsv").write_text("i\tsample\tmol\tleft\tright\tstate\n")
        summary = run_upstream(out, mode="reuse", data_root=data, resume=True)
        self.assertEqual(summary["input_units"], 5)
        self.assertEqual(summary["review_rule"], "0.2.1")
        self.assertEqual(json.loads((out / "status.json").read_text())["phase"], "complete")
        self.assertEqual(len(summary["source_tables_sha256"]), 5)
        with self.assertRaises(FileExistsError):
            run_upstream(out, mode="reuse", data_root=data)
        with self.assertRaises(ValueError):
            run_upstream(out, mode="reuse", data_root=data, resume=True)
