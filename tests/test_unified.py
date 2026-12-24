import unittest
from pathlib import Path

from merossv.cli import read
from merossv.unified import classify


def model(unit, **kwargs):
    row = dict(
        unit=unit,
        sample="child",
        source="parent1",
        origin="chrA",
        chrom="chrA",
        delta="+650",
        queue="PRIORITY",
        child_target="7",
        unresolved_alt="1",
        child_anchor="STRONG",
        source_anchor="STRONG",
    )
    row.update(kwargs)
    return row


class UnifiedReview(unittest.TestCase):
    def setUp(self):
        demo = Path(__file__).parent / "demo/expected.tsv"
        self.baseline = {(x["unit"], x["source"]): x for x in read(demo, [])}

    def test_frozen_specific_evidence_survives_no_placement(self):
        result = {r["unit"]: r for r in classify([], self.baseline, set())}
        self.assertEqual(result["a"]["queue"], "RESERVE")
        self.assertEqual(result["b"]["decision"], "MULTICOPY")
        self.assertEqual(result["c"]["decision"], "SEGMENT")
        self.assertTrue(all(r["call"] == "UNRESOLVED" for r in result.values()))

    def test_recruitment_does_not_override_parent_or_pair(self):
        rows = [
            model("ok"),
            model("tie", unresolved_alt="7"),
            model("weak"),
            model("a", parents_alt="10:10"),
        ]
        result = {
            r["unit"]: r for r in classify(rows, self.baseline, {("weak", "parent1")})
        }
        self.assertEqual(result["a"]["queue"], "CONFLICT")
        self.assertEqual(result["ok"]["queue"], "REVIEW")
        self.assertEqual(result["weak"]["decision"], "FAILED_FROZEN_PAIR")
        self.assertEqual(result["tie"]["decision"], "PARENT_NOT_LOWER")

    def test_equivalent_paths_stay_separate_across_children_and_parents(self):
        pos = "1:contig:120:200:1"
        a = model("x", child_pos=pos, source_pos=pos)
        b = dict(a, unit="y", child_pos="1:contig:100:200:1")
        sister = dict(a, unit="s", sample="sister")
        other = dict(a, unit="p", source="parent2")
        rows = classify([a, b, sister, other], {}, set())
        self.assertEqual(len(rows), 3)
        self.assertEqual({r["aliases"] for r in rows}, {"x,y", "s", "p"})
        self.assertTrue(all(r["child_target"] == "7" for r in rows))
