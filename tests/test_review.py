import shutil
import json
import hashlib
import tempfile
import unittest
from pathlib import Path

from merossv.cli import main, read, write
from merossv.review import combine
from merossv.segments import aggregate

DEMO = Path(__file__).parent / "demo"


class ReviewTests(unittest.TestCase):
    def setUp(self):
        self.units, self.segs, self.copies = [
            list(read(DEMO / (name + ".tsv"), [])) for name in ("primary", "segments", "copies")]

    def results(self):
        return [r["unit"] for r in combine(self.units, self.segs, self.copies)]

    def test_one_list(self):
        expected = ["a", "b", "c", "e"]
        self.assertEqual(self.results(), expected)
        self.units.reverse()
        self.assertEqual(self.results(), expected)

    def test_vetoes(self):
        self.units[0]["full_min"] = "99999"
        self.copies[1]["left"] = "99999"
        self.segs[2]["parent_flags"] = "1"
        self.units[4]["tier"] = "F_shared_risk"
        self.assertEqual(self.results(), [])

    def test_missing_copy(self):
        self.copies.pop()
        self.assertNotIn("b", self.results())

    def test_missing_counts_and_duplicates(self):
        self.segs.pop()
        with self.assertRaises(ValueError):
            self.results()
        self.units.append(self.units[0])
        with self.assertRaisesRegex(ValueError, "Duplicate unit"):
            self.results()

    def test_molecule_overlap(self):
        def hit(mol, l, r):
            return dict(i="1", sample="child", mol=mol, left=l, right=r, state="local")
        hits = [hit("x", "1", "1"), hit("x", "1", "1"), hit("y", "1", "0")]
        old = [dict(i="1", sample="child", zmw_hash="x", allele="ALT", state="MULTI")]
        row, = aggregate(self.units[:1], hits, old, [dict(i="1", parent_flags="0")])
        self.assertEqual((row["seg_both"], row["seg_union"], row["seg_extra"]), (1, 2, 1))

    def test_cli(self):
        with tempfile.TemporaryDirectory() as tmp:
            dest = Path(tmp) / "review.tsv"
            main([str(DEMO), "-o", str(dest)])
            self.assertEqual(list(Path(tmp).iterdir()), [dest])
            self.assertEqual(dest.read_bytes(), (DEMO / "expected.tsv").read_bytes())

    def test_output_is_protected_and_force_replaces(self):
        with tempfile.TemporaryDirectory() as tmp:
            dest = Path(tmp) / "review.tsv"
            summary = Path(tmp) / "summary.json"
            main([str(DEMO), "-o", str(dest), "--summary", str(summary)])
            original = dest.read_bytes()
            with self.assertRaises(SystemExit):
                main([str(DEMO), "-o", str(dest)])
            self.assertEqual(dest.read_bytes(), original)
            payload = json.loads(summary.read_text())
            self.assertEqual(payload['selected_units'], 4)
            self.assertEqual(payload['output_sha256'], hashlib.sha256(original).hexdigest())
            self.assertEqual(set(payload['inputs_sha256']),
                             {"primary.tsv", "segments.tsv", "copies.tsv"})
            main([str(DEMO), "-o", str(dest), "--summary", str(summary), "--force"])
            self.assertEqual(dest.read_bytes(), (DEMO / "expected.tsv").read_bytes())
            self.assertFalse(list(Path(tmp).glob(".*.tmp")))

    def test_missing_input_directory_is_reported(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(SystemExit):
                main([str(Path(tmp) / "absent"), "-o", str(Path(tmp) / "review.tsv")])

    def test_atomic_output_cleans_up_on_write_failure(self):
        with tempfile.TemporaryDirectory() as tmp:
            dest = Path(tmp) / "review.tsv"
            def broken_rows():
                yield {"unit": "partial"}
                raise RuntimeError("simulated write failure")
            with self.assertRaisesRegex(RuntimeError, "simulated write failure"):
                write(dest, ["unit"], broken_rows())
            self.assertFalse(dest.exists())
            self.assertEqual(list(Path(tmp).iterdir()), [])

    def test_recount_before_selection(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            for name in ("primary.tsv", "segments.tsv", "copies.tsv"):
                shutil.copyfile(DEMO / name, folder / name)
            (folder / "validated.tsv").write_text(
                "i\tsample\tmol\tleft\tright\tstate\n"
                + "".join(f"4\tchild\tm{i}\t1\t1\tlocal\n" for i in range(5)))
            (folder / "molecules.tsv").write_text(
                "i\tsample\tzmw_hash\tallele\tstate\n4\tchild\tm0\tALT\tSINGLE\n")
            dest = folder / "review.tsv"
            main([tmp, "-o", str(dest)])
            self.assertEqual([r["unit"] for r in read(dest, [])], ["a", "b", "d", "e"])
