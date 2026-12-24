from settings import workers
from settings import KIDS, PP, PARENTS, full, seed_offset
from pathlib import Path
import os, sys, time, hashlib, json, math, subprocess as sp, pickle, edlib, gzip
from collections import Counter, defaultdict
from multiprocessing import get_context

O = Path.cwd()
V = O.parent / "native12_v15"
S = Path(__file__).resolve().parent
F = S
sys.path.insert(0, str(F))
os.chdir(V / "native12_v12")
import compete12 as cp
from compete12 import tsv, write, rc, chroms, PARENTS, PAD

db = {c: cp.model(c) for c in chroms}
loc = cp.positions()
jobs = sorted(
    {(c, s) for c in chroms for m in db[c].values() for s in (*PARENTS, m[0])}
)
cand = tsv("../native12_v14/path_scores.tsv")
ctrl = tsv("controls.tsv")
assert {r["i"] for r in cand + ctrl} == {i for c in db for i in db[c]}

os.chdir(O)


def fastq(c, s):
    return V / "panel" / c / "reads" / s / "reads.fastq.gz"


def path(c, s):
    return Path("seeds") / f"{c}.{s}"


def save(p, x):
    temp = p.with_suffix(p.suffix + ".tmp")
    with temp.open("wb") as f:
        pickle.dump(x, f, protocol=5)
    temp.replace(p)


def read(p):
    with p.open("rb") as f:
        return pickle.load(f)


def seeds(a):
    return [
        {
            a[x : x + 41]
            for d in range(25, 1800, 53)
            for x in [PAD - d - 41 if j == 0 else len(a) - PAD + d]
        }
        for j in range(2)
    ]


def recruit(job):
    c, s = job
    p = path(c, s)
    p.mkdir(exist_ok=True, parents=True)
    done = p / "done.json"
    if done.exists():
        return
    seen = {}
    models = {}
    for i, m in db[c].items():
        if s in PARENTS or s == m[0]:
            key = seen.setdefault(m[4], i)
            models.setdefault(key, []).append(i)
    parts = []
    block = []
    n = 0
    size = 0

    def flush():
        if not block:
            return
        f = p / f"{len(parts):06}.gz"
        tmp = f.with_suffix(".tmp")
        with gzip.open(tmp, "wb", compresslevel=1) as w:
            pickle.dump(block, w, protocol=5)
        tmp.replace(f)
        parts.append(size)
        block.clear()

    with sp.Popen(
        [F / "probes", fastq(c, s)], stdin=sp.PIPE, stdout=sp.PIPE, text=True
    ) as proc:
        for i in models:
            for side, zs in enumerate(seeds(db[c][i][1]), 1):
                for z in sorted(zs):
                    print(i, side, z, file=proc.stdin)
                    print("-" + i, side, rc(z), file=proc.stdin)
        proc.stdin.close()
        for line in proc.stdout:
            hits, name, q = line.rstrip().split("\t")
            ids = [
                k
                for k in hits.split()
                if len(q) >= min(map(len, db[c][k.lstrip("-")][1:3])) - 39600
            ]
            if not ids:
                continue
            block.append((ids, "/".join(name.split("/")[:2]), q))
            n += 1
            size += len(ids)
            if size >= 1200:
                flush()
                size = 0
        assert proc.wait() == 0
    flush()
    tmp = p / "receipt.tmp"
    tmp.write_text(json.dumps(dict(c=c, s=s, models=models, parts=parts, n=n)))
    tmp.replace(done)
    print("recruited", c, s, len(models), len(parts), n, sum(parts), flush=True)


def label(q, m):
    n = len(q)
    if n < min(map(len, m[1:3])) - 39600:
        return None
    cap = n // 100
    margin = max(5, math.ceil(0.0005 * n))
    z = [edlib.align(q, x, mode="HW", task="locations", k=cap + margin) for x in m[1:3]]
    ds = [x["editDistance"] if x["editDistance"] >= 0 else cap + margin + 1 for x in z]
    if min(ds) > cap or abs(ds[0] - ds[1]) < margin:
        return None
    j = int(ds[1] < ds[0])
    if not all(
        u <= 19800 and v + 1 >= len(m[1 + j]) - 19800 for u, v in z[j]["locations"]
    ):
        return None
    return ("ALT", "REF")[j]


def score(f):
    c, s = f.parent.name.split(".")
    dest = f.with_suffix(".scored")
    if dest.exists():
        return
    with gzip.open(f, "rb") as fp:
        rows = pickle.load(fp)
    good = []
    for ids, mid, q in rows:
        for k in ids:
            i = k.lstrip("-")
            x = q if k == i else rc(q)
            v = label(x, db[c][i])
            if v:
                good.append((i, mid, v, x))
    save(dest, good)


def tasks():
    for job in jobs:
        directory = path(*job)
        info = json.loads((directory / "done.json").read_text())
        for index in range(len(info["parts"])):
            yield directory / f"{index:06}.gz"


if __name__ == "__main__":
    if sys.argv[1] == "recruit":
        try:
            with get_context("fork").Pool(workers(40)) as p:
                p.map(
                    recruit,
                    sorted(jobs, key=lambda x: -fastq(*x).stat().st_size),
                    chunksize=1,
                )
            Path("recruit.ok").touch()
        except BaseException:
            Path("recruit.failed").touch()
            raise
    elif sys.argv[1] == "score":
        with get_context("fork").Pool(workers(144)) as p:
            for n, _ in enumerate(p.imap_unordered(score, tasks(), chunksize=1), 1):
                if n % 100 == 0:
                    print("chunks", n, flush=True)
        for c, s in jobs:
            info = json.loads((path(c, s) / "done.json").read_text())
            assert all(
                (path(c, s) / f"{i:06}.scored").is_file()
                for i in range(len(info["parts"]))
            )
        Path("score.ok").touch()
