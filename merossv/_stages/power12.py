from settings import workers

"""Conditional HiFi assay, no assumption that regional depth equals depth at a physical copy."""
from compete12 import *
import random


def lengths(job):
    c, p = job
    d = dirs[c]
    with pysam.FastxFile(str(d / "reads" / p / "reads.fastq.gz")) as fq:
        ll = [len(r.sequence) for r in fq]
    return ll


def profile(job):
    c, s = job
    db = model(c)
    with open(f"reads/{c}.{s}.pkl", "rb") as fp:
        records = pickle.load(fp)
    er = {}
    for i, person, mid, v, q in records:
        if v != "REF":
            continue
        k = hashlib.sha256(mid.encode()).hexdigest()[:20]
        if (i, s, k) not in keep:
            continue
        path = db[i][2]
        z = edlib.align(q, path, mode="HW", task="path")
        steps = []
        at = 0
        for n, op in re.findall(r"(\d+)([=XID])", z["cigar"]):
            n = int(n)
            if op != "=":
                steps.append((at, op, n))
            if op != "I":
                at += n
        er.setdefault(k, (at, steps))
    return list(er.values())


def corrupt(t, errors, rng):
    # Circular resampling of empirical error runs. Correlation to base context is not retained.
    n, ops = rng.choice(errors)
    offset = rng.randrange(n)
    q = []
    pos = 0
    for repeat in range(0, len(t) + n, n):
        for a, op, l in ops:
            start = repeat + a - offset
            if start < pos or start >= len(t):
                continue
            q.append(t[pos:start])
            if op == "I":
                q.append(t[start] * l)
            if op == "X":
                q.append(t[start : start + l].translate(str.maketrans("ACGT", "CGTA")))
            pos = start + (0 if op == "I" else l)
    return "".join(q) + t[pos:]


def trial(job):
    i, p = job
    k = index[i]
    c = by[k][0]["chrom"]
    m = models[c][i]
    rng = random.Random(615000 + int(i) * 10 + seed_offset(p))
    lengths = ll[c, p]
    errors = err[c, p]
    out = []
    for typ, x in [("REF", m[2]), ("ALT", m[1])]:
        cnt = Counter()
        n = 400
        for _ in range(n):
            # Length-biased sampling of reads covering the event midpoint.
            b = rng.choices(lengths, cum_weights=weights[c, p])[0]
            left = len(x) // 2 - rng.randrange(b)
            if left < 0 or left + b > len(x):
                cnt["outside"] += 1
                continue
            if left > PAD - 200 or left + b < len(x) - PAD + 200:
                cnt["unspanned"] += 1
                continue
            read = corrupt(x[left : left + b], errors, rng)
            val = labels(read, m)
            cnt[val or "unmarked"] += 1
        out.append(
            dict(
                i=i,
                sample=p,
                truth=typ,
                n=n,
                ALT=cnt["ALT"],
                REF=cnt["REF"],
                amb=cnt["AMB"],
                outside=cnt["outside"],
                unspanned=cnt["unspanned"],
                unmarked=cnt["unmarked"],
                length_pool=len(lengths),
                error_pool=len(errors),
            )
        )
    return out


if __name__ == "__main__":
    import itertools

    keep = {
        (r["i"], r["sample"], r["molecule"])
        for r in tsv("competition.tsv")
        if r["replay"] != "."
    }
    tasks = sorted({(by[index[i]][0]["chrom"], p) for i, p, _ in keep})
    with get_context("fork").Pool(workers(len(tasks))) as pool:
        ll = dict(zip(tasks, pool.map(lengths, tasks)))
        err = dict(zip(tasks, pool.map(profile, tasks)))
    weights = {k: list(itertools.accumulate(x)) for k, x in ll.items()}
    models = {c: model(c) for c in chroms}
    jobs = sorted({(i, p) for i, p, _ in keep})
    with get_context("fork").Pool(workers(min(48, len(jobs)))) as pool:
        out = [r for v in pool.map(trial, jobs) for r in v]
    assert all(
        sum(z[k] for k in ["ALT", "REF", "amb", "outside", "unspanned", "unmarked"])
        == z["n"]
        for z in out
    )
    write("power.tsv", out)
    print("complete", len(jobs), len(out) * 400, flush=True)
