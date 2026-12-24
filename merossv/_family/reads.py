"""Re-run full-molecule competition after extending each assembly independently."""

import itertools
import math

import edlib
import pysam

from .common import rc

PAD = 20000
K = 151


def extend(conf, s, loc):
    h, c, a, b, rev = loc.split(":")
    a, b = int(a), int(b)
    with pysam.FastaFile(conf["assemblies"][s][int(h) - 1]) as f:
        seq = f.fetch(c, max(0, a - 12000), b + 12000).upper()
    if len(seq) != b - a + 24000:
        return
    return rc(seq) if rev == "1" else seq


def probes(a, b):
    sides = []
    for side in (0, 1):
        words = []
        last = -K
        bounds = [
            200,
            500,
            900,
            1300,
            1800,
            2500,
            3400,
            4400,
            5600,
            7100,
            9000,
            11500,
            14000,
            16500,
        ]
        for start, end in itertools.pairwise(bounds):
            for gap in range(max(start, last + K), end, 37):
                i = PAD - gap - K if not side else len(a) - PAD + gap
                j = PAD - gap - K if not side else len(b) - PAD + gap
                z = a[i : i + K]
                if z != b[j : j + K] or "N" in z or rc(z) in a or rc(z) in b:
                    continue
                if any(t.find(z) != t.rfind(z) for t in (a, b)):
                    continue
                words.append(z)
                last = gap
                break
        sides.append(words)
    return sides


def labels(read, model):
    _, a, b, sides, _ = model
    left, right = (
        [r for z in side if (r := read.find(z)) >= 0 and read.rfind(z) == r]
        for side in sides
    )
    if (
        min(len(left), len(right)) < 2
        or max(left) + K > min(right)
        or any(x <= y for x, y in itertools.pairwise(left))
        or any(x >= y for x, y in itertools.pairwise(right))
    ):
        return
    cap = len(read) // 100
    margin = max(5, math.ceil(0.0005 * len(read)))
    scores = []
    for t in (a, b):
        z = edlib.align(read, t, mode="HW", task="locations", k=cap + margin)
        if z["editDistance"] < 0:
            scores.append(cap + margin + 1)
        else:
            if not all(
                x <= PAD - 200 and y + 1 >= len(t) - PAD + 200
                for x, y in z["locations"]
            ):
                return "AMB"
            scores.append(z["editDistance"])
    if min(scores) > cap or abs(scores[0] - scores[1]) < margin:
        return "AMB"
    return "ALT" if scores[0] < scores[1] else "REF"
