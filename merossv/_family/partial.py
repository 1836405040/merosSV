"""When only one flank has unique probes, require the winning alignment to bridge both flanks.
This is an exploratory structure check only. No event labels or sample-specific tuning."""

import itertools
import math

import edlib

from . import reads as fr


def classify(read, m):
    _u, a, b, sides, _person = m
    side = next(i for i, z in enumerate(sides) if len(z) >= 2)
    hits = [x for z in sides[side] if (x := read.find(z)) >= 0 and read.rfind(z) == x]
    if len(hits) < 2 or any(
        (y - x) * (2 * side - 1) < 151 for x, y in itertools.pairwise(hits)
    ):
        return
    cap = len(read) // 100
    margin = max(5, math.ceil(len(read) * 0.0005))
    scores = []
    for t in (a, b):
        z = edlib.align(read, t, mode="HW", task="locations", k=cap + margin)
        scores.append(
            (
                z["editDistance"] if z["editDistance"] >= 0 else cap + margin + 1,
                all(
                    x <= fr.PAD - 500 and y + 1 >= len(t) - fr.PAD + 500
                    for x, y in z["locations"]
                ),
            )
        )
    i = int(scores[1] < scores[0])
    if (
        scores[i][0] > cap
        or not scores[i][1]
        or abs(scores[0][0] - scores[1][0]) < margin
    ):
        return "AMB"
    return ["ALT", "REF"][i]
