from settings import workers
from scan13 import *
from itertools import product
from statistics import median_low
from bisect import bisect_right


def models(c):
    with open(V12 / (c + ".pkl"), "rb") as f:
        return pickle.load(f)


def process(file):
    c, p, h = file.name.split(".")[:3]
    seq = {
        r.name: r.sequence.upper()
        for r in pysam.FastxFile(
            next(
                x["fasta"]
                for x in files(dirs[c])[1]
                if x["sample"] == p and str(x["hap"]) == h
            )
        )
    }
    qseq = {x: y for x, y in map(str.split, open(c + ".queries"))}
    db = models(c)
    hits = defaultdict(list)
    res = []
    passed = []
    for line in gzip.open(file, "rt"):
        key, x, t, y, o, u = line.split()
        i, side = key.split(".")
        x = int(x) - (len(qseq[key]) if side == "L" else 0)
        o = int(o)
        y = int(y) if o == 1 else len(seq[t]) - int(y) - 31
        hits[i].append((side, t, o, x, y - x, u))
    for i, q in current.items():
        if q["chrom"] != c:
            continue
        a, b = db[i][1:3]
        coreA = len(a) - 2 * PAD
        coreR = len(b) - 2 * PAD
        bins = defaultdict(list)
        cts = Counter(e[-1] for e in hits[i])
        for side, t, o, x, offset, u in hits[i]:
            if cts[u] > 1:
                continue
            for z in {offset // 24, (offset + 12) // 24}:
                bins[t, o, side, z].append((x, offset))
        best = {}
        sides = Counter()
        inner = Counter()
        for (t, o, side, z), vals in bins.items():
            clean = []
            for x, d in sorted(set(vals)):
                if not clean or x - clean[-1][0] >= 100:
                    clean.append((x, d))
            if len(clean) < 3:
                continue
            mid = median_low([d for _, d in clean])
            clean = [(x, d) for x, d in clean if abs(d - mid) <= 12]
            if len(clean) < 3 or clean[-1][0] - clean[0][0] < 1000:
                continue
            sides[side] += 1
            near = [x for x, d in clean if abs(x) <= 20000]
            if (
                len(near) < 3
                or min(map(abs, near)) > 8000
                or max(near) - min(near) < 1000
            ):
                continue
            inner[side] += 1
            value = (len(near), len(clean), max(near) - min(near), mid)
            key = t, o, side, mid
            best[key] = max(best.get(key, value), value)
        groups = defaultdict(lambda: defaultdict(list))
        for (t, o, side, d), v in best.items():
            groups[t, o][side].append(v)
        pairs = {}
        total = 0
        for (t, o), g in groups.items():
            for left, right in product(g["L"], g["R"]):
                l = left[3]
                r = right[3]
                if not (
                    4000 <= l <= r + 24
                    and r + 4000 <= len(seq[t])
                    and r - l <= max(coreA, coreR) + 20000
                ):
                    continue
                total += 1
                if r < l:
                    l = r = (l + r) // 2
                s = (
                    seq[t][l - 4000 : r + 4000]
                    if o == 1
                    else rc(seq[t][len(seq[t]) - r - 4000 : len(seq[t]) - l + 4000])
                )
                dl = edlib.align(a[PAD - 4000 : PAD], s[:4000], k=80)["editDistance"]
                dr = edlib.align(a[-PAD : 4000 - PAD], s[-4000:], k=80)["editDistance"]
                if min(dl, dr) < 0:
                    continue
                pairs[t, o, l, r] = dict(
                    i=i,
                    person=p,
                    hap=h,
                    ctg=t,
                    strand=o,
                    left=l,
                    right=r,
                    core=r - l,
                    ref_bp=coreR,
                    alt_bp=coreA,
                    ref_ed=edlib.align(s, b[PAD - 4000 : 4000 - PAD])["editDistance"],
                    alt_ed=edlib.align(s, a[PAD - 4000 : 4000 - PAD])["editDistance"],
                    left_ed=dl,
                    right_ed=dr,
                    left_mark=left[0],
                    right_mark=right[0],
                )
        out = []
        for k, v in sorted(
            pairs.items(),
            key=lambda x: (
                x[1]["left_ed"] + x[1]["right_ed"],
                -min(x[1]["left_mark"], x[1]["right_mark"]),
            ),
        ):
            if all(
                k[:2] != m[:2] or abs(k[2] - m[2]) > 24 or abs(k[3] - m[3]) > 24
                for m in out
            ):
                out.append(k)
        passed.extend([pairs[k] for k in out])
        res.append(
            dict(
                i=i,
                person=p,
                hap=h,
                role="source" if p == q["source"] else "other",
                markers=len(hits[i]),
                left=int(sides["L"] > 0),
                right=int(sides["R"] > 0),
                local_left=int(inner["L"] > 0),
                local_right=int(inner["R"] > 0),
                paired=total,
                valid=len(out),
            )
        )
    return res, passed


if __name__ == "__main__":
    with get_context("fork").Pool(workers(28)) as pool:
        res = pool.map(process, sorted(Path("seeds").glob("*.gz")))
    summary = [z for block, _ in res for z in block]
    paths = [z for _, block in res for z in block]
    assert len(summary) == len(current) * 4
    write("mapping.tsv", summary)
    write("paths.tsv", paths)
    print("complete", len(summary), len(paths))
    for role in ("source", "other"):
        print(role, Counter(r["valid"] for r in summary if r["role"] == role))
    for r in summary:
        if current[r["i"]]["evidence"] not in ("RETAIN", "CHECK_SHARED_ALT"):
            print(*r.values())
