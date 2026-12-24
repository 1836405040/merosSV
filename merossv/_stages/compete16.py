from settings import workers
from settings import KIDS, PP, PARENTS, full, seed_offset
from short16 import *
from power12 import corrupt
import random, itertools, re, mappy, pysam

targets = {r["i"] for r in cand}
sources = {r["i"]: r["source"] for r in cand}


def short_test(q, m, probes):
    # Reapply forward/reverse seed recruitment and scoring to counterfactuals.
    calls = set()
    for x in (q, rc(q)):
        if all(any(z in x for z in side) for side in probes):
            v = label(x, m)
            if v:
                calls.add(v)
    return calls == {"ALT"}


def classify(q, t, anchors, mapper, seq):
    # Require a positive alignment onto an intended copy in addition to ruling out rivals.
    dist = edlib.align(q, t, mode="HW", k=len(q) // 100)["editDistance"]
    if dist < 0:
        return "WEAK"
    bound = dist + max(5, math.ceil(0.0005 * len(q))) - 1
    hits = list(mapper.map(q))
    if len(hits) >= 50:
        return "CAP"
    found = set()
    for h in hits:
        if h.q_en - h.q_st < 0.75 * len(q):
            continue
        start = h.r_st - (h.q_st if h.strand == 1 else len(q) - h.q_en)
        pad = bound * 2 + 100
        lo = max(0, start - pad)
        z = edlib.align(
            q if h.strand == 1 else rc(q),
            seq[h.ctg][lo : start + len(q) + pad],
            mode="HW",
            task="locations",
            k=bound,
        )
        if z["editDistance"] < 0:
            continue
        for a, b in z["locations"]:
            matching = {
                a0
                for a0 in anchors
                for name, x, strand in [a0]
                if h.ctg == name
                and (h.strand == 1) == (strand == "+")
                and lo + a <= x + PAD - 200
                and lo + b + 1 >= x + len(t) - PAD + 200
            }
            if not matching:
                return "RIVAL"
            found.update(matching)
    if not anchors:
        return "NO_PATH"
    if not found:
        return "NO_HIT"
    return "SINGLE" if len(anchors) == 1 else "MULTI"


def profile(q, t):
    z = edlib.align(q, t, mode="HW", task="path")
    at = 0
    ops = []
    for n, op in re.findall(r"(\d+)([=XID])", z["cigar"]):
        n = int(n)
        if op != "=":
            ops.append((at, op, n))
        if op != "I":
            at += n
    return at, ops


def trial(m, probes, errors, weights, seed):
    rng = random.Random(seed)
    t = m[1]
    count = 0
    for _ in range(400):
        j = rng.choices(range(len(weights)), cum_weights=weights)[0]
        n = weights[j] - (weights[j - 1] if j else 0)
        l = len(t) // 2 - rng.randrange(n)
        if l < 0 or l + n > len(t) or l > PAD - 200 or l + n < len(t) - PAD + 200:
            continue
        q = corrupt(t[l : l + n], errors, rng)
        count += int(short_test(q, m, probes))
    return count


def run(job):
    c, s = job
    p = path(c, s)
    dest = Path("competition") / (p.name + ".pkl")
    if dest.exists():
        return
    info = json.loads((p / "done.json").read_text())
    calls = defaultdict(dict)
    for j in range(len(info["parts"])):
        for i, mid, v, q in read(p / f"{j:06}.scored"):
            calls[i, mid][v] = q
    molecules = defaultdict(dict)
    for (i, mid), vs in calls.items():
        for idx in info["models"][i]:
            if len(vs) == 1:
                v, q = next(iter(vs.items()))
                molecules[idx, mid][v] = (q, True)
            else:
                molecules[idx, mid]["AMB"] = ("", True)
    for i, person, mid, v, q in read(V / "native12_v12/reads" / f"{c}.{s}.pkl"):
        assert s == person
        molecules[i, mid].setdefault(v, (q, False))
    cc, pp = cp.files(cp.dirs[c])
    seq = dict(cp.seqs(x for x in cc + pp if x["sample"] == s))
    mapper = mappy.Aligner(
        str(V / "native12_v12/maps" / f"{c}.{s}.fa"),
        preset="map-hifi",
        k=27,
        w=19,
        best_n=50,
        n_threads=1,
    )
    assert mapper
    rec = []
    err = defaultdict(list)
    probe = {}
    cache = {}
    for (i, mid), vs in molecules.items():
        key = hashlib.sha256(mid.encode()).hexdigest()[:20]
        if len(vs) != 1 or "AMB" in vs:
            rec.append((i, s, key, "AMB", "AMB", 0, 0, "ALT" in vs))
            continue
        role, (q, short) = next(iter(vs.items()))
        m = db[c][i]
        t = m[1 if role == "ALT" else 2]
        anchors = tuple(loc[i, s, role[0], 20000, c])
        cachekey = (m[4], key, role, anchors)
        if cachekey not in cache:
            cache[cachekey] = classify(q, t, anchors, mapper, seq)
        state = cache[cachekey]
        rep = 0
        if (
            role == "REF"
            and s in PARENTS
            and i in targets
            and state in ("SINGLE", "MULTI")
        ):
            if i not in probe:
                probe[i] = seeds(m[1])
            sim = cp.project(q, m[2], m[1])
            rep = int(len(sim) == 2 and all(short_test(x, m, probe[i]) for x in sim))
            err[i].append(profile(q, t))
        rec.append((i, s, key, role, state, rep, int(short), False))
    stats = []
    if err:
        with pysam.FastxFile(str(fastq(c, s))) as fq:
            weights = list(itertools.accumulate(len(r.sequence) for r in fq))
        for i, errors in err.items():
            k = trial(
                db[c][i],
                probe[i],
                errors,
                weights,
                615000 + int(i) * 10 + seed_offset(s),
            )
            stats.append(dict(i=i, sample=s, ref_n=len(errors), sim_alt=k, sim_n=400))
    save(dest, (rec, stats))
    print("done", c, s, len(rec), len(stats), flush=True)


if __name__ == "__main__":
    Path("competition").mkdir(exist_ok=True)
    with get_context("fork").Pool(workers(24)) as pool:
        pool.map(run, jobs, chunksize=1)
