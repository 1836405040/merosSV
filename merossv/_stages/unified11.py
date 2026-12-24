from settings import workers

"""Reassess unresolved structures using multiple shared flank probes and full molecule competition.
Each chromosome has its own assemblies and FASTQs. No event labels enter this step."""
from screen11 import *
from support10 import __file__ as src10

PAD = 20000
K = 151


def setup(c):
    cc, pp = files(dirs[c])
    ctgs = dict(seqs(cc + pp))
    db = {}
    for row in kept:
        if row["chrom"] != c:
            continue
        lo, hi, p, q, delta = map(
            int, [row[k] for k in ["low", "high", "par_low", "par_high", "delta"]]
        )
        a = ctgs[row["child"]][lo - PAD : hi + max(0, delta) + PAD]
        b = ctgs[row["parent"]][p - PAD : q + max(0, -delta) + PAD]
        if row["strand"] == "-":
            b = rc(b)
        assert len(a) - len(b) == delta and a[:PAD] == b[:PAD] and a[-PAD:] == b[-PAD:]
        sides = []
        for side in [0, 1]:
            probes = []
            last = -K
            for lo2, hi2 in zip(
                [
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
                ],
                [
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
                ],
            ):
                for gap in range(max(last + K, lo2), hi2, 37):
                    start = PAD - gap - K if not side else len(a) - PAD + gap
                    z = a[start : start + K]
                    if a.count(z) != 1 or b.count(z) != 1 or rc(z) in a or rc(z) in b:
                        continue
                    if a.find(z, a.find(z) + 1) >= 0 or b.find(z, b.find(z) + 1) >= 0:
                        continue
                    probes.append(z)
                    last = gap
                    break
            sides.append(probes)
        sig = hashlib.sha256((a + "|" + b).encode()).hexdigest()
        k = row["group"]
        if k in db:
            assert db[k][-1] == sig
            continue
        db[k] = (row["sample"], a, b, sides, sig)
    print("models", c, len(db), flush=True)
    return db


def labels(read, model):
    _, a, b, sides, _ = model
    # Positive support requires two nonoverlapping unique flank probes on each side.
    hits = []
    for side in sides:
        xs = []
        for probe in side:
            u = read.find(probe)
            if u >= 0 and read.find(probe, u + 1) < 0:
                xs.append(u)
        if len(xs) < 2:
            return None
        hits.append(xs)
    if (
        max(hits[0]) + K > min(hits[1])
        or any(x <= y for x, y in zip(hits[0], hits[0][1:]))
        or any(x >= y for x, y in zip(hits[1], hits[1][1:]))
    ):
        return None
    cap = math.floor(0.01 * len(read))
    margin = max(5, math.ceil(0.0005 * len(read)))
    scores = []
    for t in (a, b):
        z = edlib.align(read, t, mode="HW", task="locations", k=cap + margin)
        if z["editDistance"] < 0:
            scores.append(cap + margin + 1)
        else:
            # Reject local repeat placements away from either necessary anchor.
            if not all(
                x <= PAD - 200 and y + 1 >= len(t) - PAD + 200
                for x, y in z["locations"]
            ):
                return "AMB"
            scores.append(z["editDistance"])
    if min(scores) > cap or abs(scores[0] - scores[1]) < margin:
        return "AMB"
    return "ALT" if scores[0] < scores[1] else "REF"


def run(job):
    c, s = job
    d = dirs[c]
    path = d / "reads" / s / "reads.fastq.gz"
    models = {
        i: (k, m)
        for i, (k, m) in enumerate(allmodels[c].items(), 1)
        if s == m[0] or s in PARENTS
    }
    by = defaultdict(lambda: defaultdict(set))
    n = 0
    with sp.Popen(
        [Path(src10).with_name("probes"), path],
        stdin=sp.PIPE,
        stdout=sp.PIPE,
        text=True,
    ) as proc:
        for i, (_, m) in models.items():
            if min(map(len, m[3])) < 2:
                continue
            for h, side in enumerate(m[3], 1):
                for z in side:
                    print(i, h, z, file=proc.stdin)
                    print(-i, h, rc(z), file=proc.stdin)
        proc.stdin.close()
        for line in proc.stdout:
            ids, name, read = line.rstrip().split("\t")
            n += 1
            zmw = "/".join(name.split("/")[:2])
            for j in map(int, ids.split()):
                i = abs(j)
                v = labels(read if j > 0 else rc(read), models[i][1])
                if v:
                    by[i][zmw].add(v)
        assert proc.wait() == 0
    rows = []
    for i, (k, m) in models.items():
        ct = Counter(next(iter(x)) if len(x) == 1 else "AMB" for x in by[i].values())
        rows.append(
            dict(
                group=k,
                person=s,
                left=len(m[3][0]),
                right=len(m[3][1]),
                ALT=ct["ALT"],
                REF=ct["REF"],
                AMB=ct["AMB"],
                signature=m[4],
            )
        )
    print("done", c, s, n, len(rows), flush=True)
    write("runs/" + c + "_" + s + ".tsv", rows)
    return rows


if __name__ == "__main__":
    assert sha("pairs.tsv") == json.loads(Path("freeze.json").read_text())["pairs"]
    kept = tsv("pairs.tsv")
    Path("runs").mkdir(exist_ok=True)
    chroms = sorted({r["chrom"] for r in kept})
    with get_context("fork").Pool(workers(len(chroms))) as pool:
        allmodels = dict(zip(chroms, pool.map(setup, chroms)))
    jobs = [
        (c, s)
        for c in chroms
        for s in sorted({r["sample"] for r in kept if r["chrom"] == c} | set(PARENTS))
    ]
    with get_context("fork").Pool(workers(min(32, max(1, len(jobs))))) as pool:
        rows = [r for block in pool.map(run, jobs) for r in block]
    assert (
        len({(r["group"], r["person"]) for r in rows})
        == len(rows)
        == len(group(kept)) * 3
    )
    write("molecules.tsv", rows)
    print("complete", len(rows), flush=True)
