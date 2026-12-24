from settings import workers
from family12 import *
import mappy, re


def positions():
    out = defaultdict(list)
    for f in Path("hits").glob("*.tsv"):
        parts = f.stem.split(".")
        for line in open(f):
            tag, ctg, x = line.split()
            i, typ, n, ori = tag.split(".")
            out[i, parts[1], typ, int(n), parts[0]].append((ctg, int(x), ori))
    return out


def project(read, ref, alt):
    # Keep empirical errors outside the edit. Do not extend the read on deletion.
    z = edlib.align(read, ref, mode="HW", task="path")
    a, b = z["locations"][0]
    l = PAD
    r = l + max(0, len(ref) - len(alt))
    d = max(0, len(alt) - len(ref))
    assert ref[:l] + alt[l : l + d] + ref[r:] == alt
    if a >= l or b + 1 <= r:
        return []
    j = a
    u = 0
    pos = {}
    for n, op in re.findall(r"(\d+)([=XID])", z["cigar"]):
        n = int(n)
        if op != "I":
            for t in (l, r):
                if j <= t < j + n:
                    pos[t] = u + (t - j if op != "D" else 0)
            j += n
        if op != "D":
            u += n
    if l not in pos or r not in pos:
        return []
    q = read[: pos[l]] + alt[l : l + d] + read[pos[r] :]
    return [q[: len(read)], q[-len(read) :]]


def check(job):
    c, s = job
    db = model(c)
    with open(f"reads/{c}.{s}.pkl", "rb") as f:
        reads = pickle.load(f)
    cc, pp = files(dirs[c])
    seq = dict(seqs(x for x in cc + pp if x["sample"] == s))
    f = Path(f"maps/{c}.{s}.fa")
    with f.open("w") as out:
        for k, v in seq.items():
            out.write(">" + k + "\n" + v + "\n")
    al = mappy.Aligner(str(f), preset="map-hifi", k=27, w=19, best_n=50, n_threads=1)
    assert al
    result = []

    def classify(q, t, anchors):
        dist = edlib.align(q, t, mode="HW")["editDistance"]
        bound = dist + max(5, math.ceil(0.0005 * len(q))) - 1
        hits = list(al.map(q))
        other = False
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
                if not any(
                    h.ctg == name
                    and (h.strand == 1) == (strand == "+")
                    and lo + a <= x + PAD - 200
                    and lo + b + 1 >= x + len(t) - PAD + 200
                    for name, x, strand in anchors
                ):
                    other = True
        if len(hits) >= 50:
            return "CAP"
        if other:
            return "RIVAL"
        if not anchors:
            return "NO_PATH"
        return "MULTI" if len(anchors) > 1 else "SINGLE"

    for i, person, mid, v, q in reads:
        m = db[i]
        a, b = m[1:3]
        typ = v[0]
        t = a if typ == "A" else b
        anchors = loc[i, s, typ, 20000, c]
        status = classify(q, t, anchors)
        rec = dict(
            i=i,
            sample=s,
            role=v,
            molecule=hashlib.sha256(mid.encode()).hexdigest()[:20],
            bp=len(q),
            state=status,
            replay=".",
        )
        if s in PARENTS and v == "REF" and status in ("SINGLE", "MULTI"):
            sim = project(q, b, a)
            calls = [labels(x, m) for x in sim]
            rec["replay"] = (
                "DETECTED"
                if len(calls) == 2 and all(x == "ALT" for x in calls)
                else "LOST"
            )
        result.append(rec)
    print(c, s, len(result), flush=True)
    return result


if __name__ == "__main__":
    loc = positions()
    Path("maps").mkdir(exist_ok=True)
    jobs = [tuple(p.stem.split(".")) for p in sorted(Path("reads").glob("*.pkl"))]
    with get_context("fork").Pool(workers(min(32, max(1, len(jobs))))) as p:
        res = [z for block in p.map(check, jobs) for z in block]
    assert len(res) == sum(int(r["alt"]) + int(r["ref"]) for r in tsv("observed.tsv"))
    write("competition.tsv", res)
    print("COMPLETE", len(res), flush=True)
