"""Recollect existing family calls by ZMW; query read tiles in both haplotypes without truth inputs."""

import hashlib
import subprocess as sp
from collections import defaultdict

from . import reads as fr
from .common import rc
from .partial import classify


def work(job, root, rows, models):
    c, s = job
    by = defaultdict(dict)
    path = root / "native12_v15/panel" / c / "reads" / s / "reads.fastq.gz"
    with sp.Popen(
        [root / "workers/probes", path], stdin=sp.PIPE, stdout=sp.PIPE, text=True
    ) as proc:
        for i, m in models[c].items():
            single = rows[i]["recruitment"] == "one_side"
            for h, side in enumerate(m[3], 1):
                if single and len(side) < 2:
                    continue
                for w in side:
                    print(i, 3 if single else h, w, file=proc.stdin)
                    print(-i, 3 if single else h, rc(w), file=proc.stdin)
        proc.stdin.close()
        for l in proc.stdout:
            ids, name, seq = l.rstrip().split("\t")
            z = hashlib.sha256("/".join(name.split("/")[:2]).encode()).hexdigest()[:20]
            for n in map(int, ids.split()):
                i = abs(n)
                q = seq if n > 0 else rc(seq)
                f = classify if rows[i]["recruitment"] == "one_side" else fr.labels
                v = f(q, models[c][i])
                if v and v != "AMB":
                    by[i, z][v] = q
                elif v:
                    by[i, z]["AMB"] = ""
        if proc.wait():
            raise RuntimeError(f"Probe recruitment failed for {s} {c}")
    result = {
        (i, s, z): (v, q)
        for (i, z), m in by.items()
        if len(m) == 1
        for v, q in m.items()
        if v != "AMB"
    }
    print(c, s, len(result), flush=True)
    return result


def scan(job):
    s, h, fa, root, out = job
    path = out / f"{s}.{h}.hits"
    with path.with_suffix(".tmp").open("w") as f:
        sp.run([root / "workers/find", out / f"{s}.words", fa], stdout=f, check=True)
    path.with_suffix(".tmp").replace(path)
    print("hits", s, h, path.stat().st_size, flush=True)
