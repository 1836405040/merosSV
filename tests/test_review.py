import tempfile
import unittest
from pathlib import Path

from meresv.cli import main, read
from meresv.review import combine
from meresv.segments import aggregate

DEMO = Path(__file__).parent / "demo"


class ReviewTests(unittest.TestCase):
    def setUp(self):
        self.units, self.segs, self.copies = [
            list(read(DEMO / (name + ".tsv"), [])) for name in ("units", "segments", "copies")]

    def results(self):
        return {r["unit"]: r["evidence"] for r in combine(self.units, self.segs, self.copies)}

    def test_parallel(self):
        expected = {"a": "PAIR", "b": "MULTI_REF", "c": "JUNCTION",
                    "d": ".", "e": "PAIR+JUNCTION"}
        self.assertEqual(self.results(), expected)
        self.units.reverse()
        self.assertEqual(self.results(), expected)

    def test_vetoes(self):
        self.units[0]["full_min"] = "99999"
        self.copies[1]["left"] = "99999"
        self.segs[2]["parent_flags"] = "1"
        self.units[4]["tier"] = "F_shared_risk"
        self.assertEqual(set(self.results().values()), {"."})

    def test_missing_copy(self):
        self.copies.pop()
        self.assertEqual(self.results()["b"], ".")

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
            dest = Path(tmp) / "demo"
            args = ["review", "-o", str(dest)]
            for key in ("units", "copies", "segments"):
                args.extend(["--" + key, str(DEMO / (key + ".tsv"))])
            main(args)
            self.assertEqual((dest/"review.tsv").read_bytes(), (DEMO/"expected.tsv").read_bytes())
