"""Sequence-only family context audit of discovered allele pairs; no truth input."""

import hashlib
import subprocess
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from multiprocessing import get_context

import edlib
import pysam

from .common import cfg, rc, regional, tab


@lru_cache(None)
def fasta(s, h):
    return pysam.FastaFile(people[s][h - 1])


def placements(q, t, s):
    w = int(q[t + "_len"])
    return [
        (s, h, c, b, b + w, neg ^ int(q[t + "_rev"])) for h, c, b, neg in hits[s, q[t]]
    ]


def window(pt):
    s, h, c, a, b, rev = pt
    f = fasta(s, h)
    l = f.fetch(c, max(0, a - 100000), a).upper()
    r = f.fetch(c, b, b + 100000).upper()
    return (rc(r)[::-1], rc(l)) if rev else (l[::-1], r)


def compare(x, y):
    def score(a, b):
        n = 0
        for i in range(0, 96000, 10000):
            u = a[i : i + 5000]
            if len(u) != 5000 or "N" in u:
                continue
            v = b[max(0, i - 2000) : i + 7000]
            if (
                len(v) >= 4975
                and edlib.align(u, v, mode="HW", k=25)["editDistance"] >= 0
            ):
                n += 1
        return n

    return tuple(score(a, b) for a, b in zip(x, y))


def work(row):
    u, p = row
    kid = u.split(".")[0]
    assert kid in trio["children"]
    q = queries[u]
    a = placements(q, "alt", kid)
    b = placements(q, "ref", p)
    if len(a) != 1 or len(b) != 1:
        return None
    x = window(a[0])
    l, r = compare(x, window(b[0]))

    def alt(s):
        return placements(q, "alt", s)

    def test(s):
        return [compare(x, window(pt)) for pt in alt(s)]

    def fmt(z):
        return ",".join("{}:{}".format(*t) for t in z) or "."

    ps = [v for s in parents for v in test(s)]

    def loc(z):
        _s, h, c, a, b, v = z
        return f"{h}:{c}:{a}:{b}:{v}"

    return {
        "unit": u,
        "chrom": q["chrom"],
        "source": p,
        "delta": q["delta"],
        "child_pos": loc(a[0]),
        "source_pos": loc(b[0]),
        "left": l,
        "right": r,
        "parents_alt": fmt(ps),
    }


def extract(job):
    """Decode the two actual regional allele strings including all equivalent shifts."""
    c, rows = job
    if not rows:
        return []
    seq = {
        name: t
        for s in trio["parents"] + trio["children"]
        for name, t in regional(root, c, s)
    }
    result = []
    for r in rows:
        x, y, p, q, d = (
            int(r[k]) for k in ("low", "high", "par_low", "par_high", "delta")
        )
        a = seq[r["child"]][x - 8000 : y + max(0, d) + 8000]
        b = seq[r["parent"]][p - 8000 : q + max(0, -d) + 8000]
        if r["strand"] == "-":
            b = rc(b)
        if len(a) - len(b) != d or a[:8000] != b[:8000] or a[-8000:] != b[-8000:]:
            raise ValueError(f"Ledger / assembly mismatch, line {r['line']}")
        a, b = min((a, b), (rc(a), rc(b)))
        sig = hashlib.sha256((a + "|" + b).encode()).hexdigest()[:24]
        u = f"{r['sample']}.{c}.{sig}"
        result.append((r["line"], u, r["parent"].split(".")[0], a, b))
    return result


def find(job):
    s, h, path = job
    with (folder / f"{s}.{h}.hits").open("w") as f:
        subprocess.run(
            [root / "workers/find", folder / "pairs.query", path], stdout=f, check=True
        )


def generate(base, directory, workers):
    global root, folder, trio, parents, people, hits, queries
    root, folder = base, directory
    trio = cfg(root)
    parents = trio["parents"]
    people = trio["assemblies"]
    ledger = defaultdict(list)
    for r in tab(root / "native12_v15/native12_v11/ledger.tsv"):
        ledger[r["chrom"]].append(r)
    words = {}
    queries = {}
    lines = {}
    with get_context("fork").Pool(
        min(workers, len(ledger)), maxtasksperchild=2
    ) as pool:
        for entries in pool.imap(extract, ledger.items()):
            for line, u, s, a, b in entries:
                lines[line] = (u, s)
                if u in queries:
                    continue
                row = {"unit": u, "chrom": u.split(".")[1], "delta": len(a) - len(b)}
                for label, w in [("alt", a), ("ref", b)]:
                    key = min(w, rc(w))
                    row[label] = str(words.setdefault(key, len(words)))
                    row[label + "_len"] = len(w)
                    row[label + "_rev"] = int(w != key)
                queries[u] = row
    print("Local allele pairs:", len(queries), flush=True)
    with (folder / "pairs.query").open("w") as f:
        for w, i in words.items():
            print(str(i) + "+", w, file=f)
            print(str(i) + "-", rc(w), file=f)
    del words
    with ThreadPoolExecutor(min(workers, 10)) as pool:
        list(
            pool.map(
                find,
                [
                    (s, h, path)
                    for s, ps in people.items()
                    for h, path in enumerate(ps, 1)
                ],
            )
        )
    hits = defaultdict(list)
    for s in people:
        for h in [1, 2]:
            with (folder / f"{s}.{h}.hits").open() as f:
                for line in f:
                    n, c, b = line.split()
                    hits[s, n[:-1]].append((h, c, int(b), int(n[-1] == "-")))
    jobs = sorted(set(lines.values()))
    with get_context("fork").Pool(min(workers, 20)) as pool:
        rows = [r for r in pool.map(work, jobs, chunksize=10) if r]
    print("Unique pair placements:", len(rows), flush=True)
    return lines, rows
