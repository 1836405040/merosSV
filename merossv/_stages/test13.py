from settings import workers
from chain13 import *
from compete12 import project
from power12 import corrupt
import random, itertools, mappy

other = [v for v in tsv("paths.tsv") if v["person"] != current[v["i"]]["source"]]


def probes(a, b):
    out = []
    for side in (0, 1):
        z = []
        last = -K
        for low, high in zip(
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
            for gap in range(max(low, last + K), high, 37):
                start = PAD - gap - K if not side else len(a) - PAD + gap
                t = a[start : start + K]
                if all(
                    x.count(t) == 1 and x.find(t, x.find(t) + 1) < 0 and rc(t) not in x
                    for x in (a, b)
                ):
                    z.append(t)
                    last = gap
                    break
        out.append(z)
    return out


def check(job):
    c, p = job
    d = dirs[c]
    db = models(c)
    path = d / "reads" / p / "reads.fastq.gz"
    seq = dict(seqs([z for z in files(dirs[c])[1] if z["sample"] == p]))
    mapper = mappy.Aligner(
        str(V12 / f"maps/{c}.{p}.fa"),
        preset="map-hifi",
        k=27,
        w=19,
        best_n=50,
        n_threads=1,
    )
    assert mapper
    ms = {}
    bounds = {}
    result = {}
    state = {}
    for j, r in enumerate(other, 1):
        i = r["i"]
        if p != r["person"] or c != current[i]["chrom"]:
            continue
        ctg = r["ctg"]
        s = seq[ctg]
        o = int(r["strand"])
        l = int(r["left"])
        h = int(r["right"])
        if o < 0:
            s = rc(s)
        result[j] = dict(
            path=j,
            i=i,
            parent=p,
            hap=r["hap"],
            ctg=ctg,
            left=l,
            right=h,
            strand=o,
            context=".",
            left_probes=0,
            right_probes=0,
        )
        if l < PAD or h + PAD > len(s):
            result[j]["context"] = "EDGE"
            continue
        own = s[l - PAD : h + PAD]
        a, b = db[i][1:3]
        delta = int(current[i]["delta"])

        def similar(t, dist):
            return int(dist) <= max(
                10, round(0.01 * (len(t) - 2 * PAD + 8000))
            ) and abs(len(t) - len(own)) <= max(10, round(0.01 * (len(t) - 2 * PAD)))

        if similar(b, r["ref_ed"]) and int(r["alt_ed"]) - int(r["ref_ed"]) >= 5:
            context = "REF_LIKE"
            alt = own[:PAD] + a[PAD : PAD + max(0, delta)] + own[PAD + max(0, -delta) :]
        elif similar(a, r["alt_ed"]) and int(r["ref_ed"]) - int(r["alt_ed"]) >= 5:
            context = "ALT_LIKE"
            alt = own[:PAD] + b[PAD : PAD + max(0, -delta)] + own[PAD + max(0, delta) :]
        else:
            context = "DIVERGENT"
            alt = own[:PAD] + a[PAD : len(a) - PAD] + own[len(own) - PAD :]
        sides = probes(own, alt)
        result[j].update(
            context=context, left_probes=len(sides[0]), right_probes=len(sides[1])
        )
        ms[j] = (p, alt, own, sides, ".")
        bounds[j] = (ctg, o, l, h)
    data = defaultdict(lambda: defaultdict(set))
    reads = {}
    with sp.Popen(
        [Path(src10).with_name("probes"), path],
        stdin=sp.PIPE,
        stdout=sp.PIPE,
        text=True,
    ) as proc:
        for j, m in ms.items():
            if min(map(len, m[3])) < 2:
                continue
            for side, zz in enumerate(m[3], 1):
                for z in zz:
                    print(j, side, z, file=proc.stdin)
                    print(-j, side, rc(z), file=proc.stdin)
        proc.stdin.close()
        for line in proc.stdout:
            ids, name, raw = line.rstrip().split("\t")
            mid = "/".join(name.split("/")[:2])
            for val in map(int, ids.split()):
                read = raw if val > 0 else rc(raw)
                j = abs(val)
                v = labels(read, ms[j])
                if v:
                    data[j][mid].add(v)
                    reads[j, mid, v] = read
        assert proc.wait() == 0

    def compete(j, q, template):
        ctg, o, l, h = bounds[j]
        bound = (
            edlib.align(q, template, mode="HW")["editDistance"]
            + max(5, math.ceil(0.0005 * len(q)))
            - 1
        )
        hits = list(mapper.map(q))
        if len(hits) >= 50:
            return "CAP"
        found = False
        for z in hits:
            if z.q_en - z.q_st < 0.75 * len(q):
                continue
            start = z.r_st - (z.q_st if z.strand == 1 else len(q) - z.q_en)
            pad = 2 * bound + 100
            x = max(0, start - pad)
            t = seq[z.ctg]
            dv = edlib.align(
                q if z.strand == 1 else rc(q),
                t[x : start + len(q) + pad],
                mode="HW",
                task="locations",
                k=bound,
            )
            if dv["editDistance"] < 0:
                continue
            for a, b in dv["locations"]:
                u, v = (
                    (x + a, x + b + 1)
                    if z.strand == 1
                    else (len(t) - x - b - 1, len(t) - x - a)
                )
                if z.ctg != ctg or z.strand != o or u > l - 200 or v < h + 200:
                    return "RIVAL"
                found = True
        return "OWN" if found else "UNPLACED"

    detail = []
    pool = defaultdict(list)
    for j in ms:
        for mid, vals in data[j].items():
            if vals != {"REF"}:
                continue
            q = reads[j, mid, "REF"]
            m = ms[j]
            status = compete(j, q, m[2])
            sim = "."
            if status == "OWN" and result[j]["context"] == "REF_LIKE":
                replay = project(q, m[2], m[1])
                sim = (
                    "DETECTED"
                    if replay and all(labels(y, m) == "ALT" for y in replay)
                    else "LOST"
                )
                pool[j].append(q)
            detail.append(
                dict(
                    path=j,
                    i=result[j]["i"],
                    molecule=hashlib.sha256(mid.encode()).hexdigest()[:20],
                    status=status,
                    replay=sim,
                )
            )
    if pool:
        with pysam.FastxFile(str(path)) as f:
            ll = list(itertools.accumulate(len(r.sequence) for r in f))
    for j, r in result.items():
        rr = [v for v in detail if v["path"] == j]
        r.update(
            raw=len(rr),
            competitive=sum(v["status"] == "OWN" for v in rr),
            rival=sum(v["status"] == "RIVAL" for v in rr),
            alternative=sum(v == {"ALT"} for v in data[j].values()),
            amb=sum(v != {"ALT"} and v != {"REF"} for v in data[j].values()),
            replay=sum(v["replay"] == "DETECTED" for v in rr) if pool[j] else ".",
            sim_n=0,
            sim_alt=".",
            sim_ref=".",
        )
        if not pool[j]:
            continue
        rng = random.Random(615000 + j)
        m = ms[j]
        errors = []
        for q in pool[j]:
            at = 0
            ops = []
            for n, op in __import__("re").findall(
                r"(\d+)([=XID])", edlib.align(q, m[2], mode="HW", task="path")["cigar"]
            ):
                n = int(n)
                if op != "=":
                    ops.append((at, op, n))
                if op != "I":
                    at += n
            errors.append((at, ops))
        for typ, t in [("ALT", m[1]), ("REF", m[2])]:
            count = 0
            for _ in range(400):
                j0 = rng.choices(range(len(ll)), cum_weights=ll)[0]
                length = ll[j0] - (ll[j0 - 1] if j0 else 0)
                start = len(t) // 2 - rng.randrange(length)
                if (
                    start < 0
                    or start + length > len(t)
                    or start > PAD - 200
                    or start + length < len(t) - PAD + 200
                ):
                    continue
                count += int(
                    labels(corrupt(t[start : start + length], errors, rng), m) == typ
                )
            r["sim_" + typ.lower()] = count
            r["sim_n"] = 400
    print("done", c, p, len(ms), len(detail), flush=True)
    return list(result.values()), detail


if __name__ == "__main__":
    jobs = sorted({(current[r["i"]]["chrom"], r["person"]) for r in other})
    with get_context("fork").Pool(workers(min(32, max(1, len(jobs))))) as pool:
        res = pool.map(check, jobs)
    write("other_parent.tsv", [r for z, _ in res for r in z])
    write("molecules.tsv", [r for _, z in res for r in z])
    print("COMPLETE", flush=True)
