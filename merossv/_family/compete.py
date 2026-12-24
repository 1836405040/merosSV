"""Joint full-length placement and target flank linkage for reads supporting a candidate."""

import math
from collections import Counter, defaultdict
from functools import lru_cache
from multiprocessing import get_context

import edlib
import pysam

from .common import cfg, dump, rc


@lru_cache(None)
def fa(s, h):
    return pysam.FastaFile(conf["assemblies"][s][h - 1])


def score(j):
    i, s, z, v, q, ts = reads[j]
    r = rows[i]
    kid = r["unit"].split(".")[0]
    assert kid in conf["children"] and s in (kid, *conf["parents"])
    child = s == kid
    source = s == r["source"]
    a, b = models[r["origin"]][i][1:3]
    t = a if v == "ALT" else b
    n = len(q)
    m = max(5, math.ceil(n * 0.0005))
    hit = edlib.align(q, t, mode="HW", task="locations", k=n // 100)
    d = hit["editDistance"]
    assert d >= 0
    l = min(20000 - x for x, y in hit["locations"])
    rt = min(y + 1 - len(t) + 20000 for x, y in hit["locations"])
    h0, c0, x0, y0, rev0 = r["child_pos" if child else "source_pos"].split(":")
    low, high = int(x0) + 8000, int(y0) - 8000
    # Independent nonoverlapping tiles must support the same placement and strand.
    # Track linkage to the original locus even when its assembly lacks the read's allele.
    sides = [set(), set()]
    unique = [set(), set()]
    bins = defaultdict(list)
    for off, w in ts:
        coords = hits[s, w]
        for h, c, pos, neg in coords:
            x = pos - (n - 512 - off if neg else off)
            bins[h, c, neg, x // 500].append((x, off))
            if not (child or source) or (h, c, neg) != (int(h0), c0, int(rev0)):
                continue
            if off + 512 <= l:
                side = 0
            elif off >= n - rt:
                side = 1
            else:
                continue
            y = pos if not neg else -pos - 512
            edge = (
                (low if not neg else -high)
                if side == 0
                else (high if not neg else -low)
            )
            expect = edge + off - (l if side == 0 else n - rt)
            if abs(y - expect) <= max(50, n // 100):
                sides[side].add(off)
                if len(coords) == 1:
                    unique[side].add(off)
    cand = []
    for (h, c, neg, k), vals in bins.items():
        vals = vals + bins.get((h, c, neg, k + 1), [])
        starts = {off for x, off in vals}
        if len(starts) < 2 or max(starts) - min(starts) < 1024:
            continue
        cand.append(
            (len(starts), h, c, neg, sorted(x for x, off in vals)[len(vals) // 2])
        )
    seen = defaultdict(list)
    best = {}
    bound = d + m
    reverse = rc(q)
    for _, h, c, neg, x in sorted(cand, reverse=True):
        done = seen[h, c, neg]
        if any(abs(x - xx) < 250 for xx in done):
            continue
        done.append(x)
        pad = 1250 + bound
        start = max(0, x - pad)
        if x + n + pad < start:
            continue
        seq = fa(s, h).fetch(c, start, x + n + pad).upper()
        if len(seq) < n - bound:
            continue
        al = edlib.align(
            reverse if neg else q, seq, mode="HW", task="locations", k=bound
        )
        ed = al["editDistance"]
        if ed < 0:
            continue
        for left, right in al["locations"]:
            u = start + left
            end = start + right + 1
            target = (
                (child or source)
                and (h, c, neg) == (int(h0), c0, int(rev0))
                and u <= low - 200
                and end >= high + 200
            )
            label = "target" if target else "other"
            best[label] = min(
                best.get(label, (bound + 1, "")), (ed, f"{h}:{c}:{u}:{end}")
            )
    tgt = best.get("target", (bound + 1, "."))[0]
    other, place = best.get("other", (bound + 1, "."))
    if other <= min(tgt, d) - m:
        tag = "OTHER_BETTER"
    elif other < d + m:
        tag = "OTHER_CLOSE"
    elif tgt < d + m:
        tag = "TARGET"
    elif min(map(len, sides)):
        tag = "FLANK_LINKED"
    else:
        tag = "UNPLACED"
    return {
        "idx": i,
        "unit": r["unit"],
        "sample": s,
        "role": "child" if child else "source" if source else "other",
        "zmw": z,
        "allele": v,
        "bp": n,
        "ed": d,
        "margin": m,
        "own_ed": tgt if "target" in best else ".",
        "other_ed": other if "other" in best else ".",
        "other_place": place,
        "left": l,
        "right": rt,
        "tiles_l": len(sides[0]),
        "tiles_r": len(sides[1]),
        "unique_l": len(unique[0]),
        "unique_r": len(unique[1]),
        "state": tag,
    }


def place(base, out, candidates, paths, records, workers):
    global conf, rows, models, reads, hits
    conf = cfg(base)
    rows, models, reads = candidates, paths, records
    if not reads:
        return []
    hits = defaultdict(list)
    for s in conf["assemblies"]:
        for h in [1, 2]:
            for line in (out / f"{s}.{h}.hits").open():
                n, c, b = line.split()
                hits[s, int(n[:-1])].append((h, c, int(b), int(n[-1] == "-")))
    print(len(hits), sum(map(len, hits.values())), flush=True)
    with get_context("fork").Pool(min(workers, 24)) as pool:
        items = pool.map(score, range(len(reads)), chunksize=2)
    dump(out / "placements.tsv", items)
    print(Counter((x["role"], x["allele"], x["state"]) for x in items))

    return items
