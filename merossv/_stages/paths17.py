from settings import KIDS, PP, PARENTS, full, seed_offset
import csv, pickle, hashlib, json, sys, itertools, math
from pathlib import Path
from collections import Counter, defaultdict
import pysam

O = Path.cwd()
V = O.parent / "native12_v15"
U = O.parent / "native12_v16"
W = V / "native12_v12"


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def rows(p):
    with open(p) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(p, ls):
    with open(p, "w") as f:
        fields = {
            "copies.tsv": "i parent hap ctg pos left right",
            "validated.tsv": "i sample mol left right margin start end state",
        }
        if not ls and p not in fields:
            return
        w = csv.DictWriter(
            f,
            fieldnames=list(ls[0]) if ls else fields[p].split(),
            delimiter="\t",
            lineterminator="\n",
        )
        w.writeheader()
        w.writerows(ls)


def rc(t):
    return t.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def parse(paths):
    out = defaultdict(set)
    for p, s, h in paths:
        for line in p.open():
            key, ctg, pos = line.split()
            i, t, n, strand = key.split(".")
            out[i, s, t, int(n)].add((h, ctg, int(pos), strand))
    return out


def main():

    manifest = json.loads(Path("parent.json").read_text())
    fa = {(k.split(".")[0], k[-1]): Path(f) for f, k in manifest["files"]}
    fa.update({(s, h): full(s, h) for s in KIDS for h in ("1", "2")})
    cache = {k: pysam.FastaFile(str(f)) for k, f in fa.items()}
    query = [
        (
            Path(f"{s}.hap{h}.tsv") if s in PP else W / "hits" / f"check.{s}.{h}.tsv",
            s,
            h,
        )
        for s, h in fa
    ]
    full_hits = parse(query)
    local = parse(
        [
            (f, f.stem.split(".")[1], f.stem.split(".")[0])
            for f in (W / "hits").glob("*.tsv")
            if not f.name.startswith("check.")
        ]
    )
    base = rows(U / "path_scores.tsv")
    d = {r["i"]: r for r in base}
    models = {
        i: m
        for file in sorted(W.glob("*.pkl"))
        for i, m in pickle.loads(file.read_bytes()).items()
        if i in d
    }
    assert set(models) == set(d)

    def window(f, ctg, pos, o, q):
        n = len(q)
        sz = f.get_reference_length(ctg)
        l = max(0, pos - 500000)
        h = min(sz, pos + n + 500000)
        t = f.fetch(ctg, l, h).upper()
        assert t[pos - l : pos - l + n] == (q if o == "+" else rc(q))
        a, b = t[: pos - l], t[pos - l + n :]
        return (a[::-1], b) if o == "+" else (rc(b)[::-1], rc(a))

    def pre(a, b):
        low, hi = 0, min(len(a), len(b))
        while low < hi:
            mid = (low + hi + 1) // 2
            if a[:mid] == b[:mid]:
                low = mid
            else:
                hi = mid - 1
        return low

    def extend(u, v):
        return [20000 + pre(x, y) for x, y in zip(u, v)]

    def match(i, s, role, n=20000):
        return sorted(full_hits[i, s, role, n])

    def phits(i, role, n):
        return sum(len(match(i, p, role, n)) for p in PP)

    stats = []
    placed = []
    bg = {}
    for i, r in d.items():
        s, a, b, _, _ = models[i]
        c = r["chrom"]
        p = r["source"]
        assert s == r["sample"] and s in KIDS
        aa = match(i, s, "A")
        rr = match(i, p, "R")
        local_a = sorted(x for x in local[i, s, "A", 20000] if x[0] == c)
        local_r = sorted(x for x in local[i, p, "R", 20000] if x[0] == c)
        assert local_a
        target = r["group"].split("|")[1]
        x0 = int(r["group"].split("|")[2]) - 20000
        assert (c, target, x0, "+") in local_a
        assert int(r["child_assembly"]) == int(bool(aa))
        # Match outer flanks only after exact event context, with a cap per side.
        child = [window(cache[s, h], k, x, o, a) for h, k, x, o in aa]
        par = [window(cache[p, h], k, x, o, b) for h, k, x, o in rr] if child else []
        pairs = [extend(u, v) for u in child for v in par]
        span = max(pairs, key=lambda t: (min(t), sum(t)), default=[0, 0])
        # Equal-likelihood copies share one vote. A separate assembly-context diagnostic is never a molecule.
        if len(local_a) > 1 and child:
            key = c, s
            if key not in bg:
                bg[key] = {
                    x.name: x.sequence.upper()
                    for x in pysam.FastxFile(str(W / "maps" / f"{c}.{s}.fa"))
                }
            for _, k, x, o in local_a:
                seq = bg[key][k]
                n = len(a)
                assert seq[x : x + n] == (a if o == "+" else rc(a))
                l = seq[max(0, x - 500000) : x]
                h = seq[x + n : x + n + 500000]
                flanks = (l[::-1], h) if o == "+" else (rc(h)[::-1], rc(l))
                both = max(
                    (extend(flanks, v) for v in child), key=lambda t: (min(t), sum(t))
                )
                placed.append(
                    dict(
                        i=i,
                        ctg=k,
                        offset=x,
                        strand=o,
                        target=int(k == target and x == x0 and o == "+"),
                        left=both[0],
                        right=both[1],
                        weight=1 / len(local_a),
                    )
                )
        canon = min((a, b), (rc(a), rc(b)))
        sign = hashlib.sha256(("|".join(canon)).encode()).hexdigest()[:24]
        # Compress only review-equivalent models, retaining reported coordinates.
        identity = (
            (s, c, sign, aa[0][:3], p, rr[0][:3])
            if len(aa) == len(rr) == 1
            else ("unmerged", i)
        )
        eq = hashlib.sha256(repr(identity).encode()).hexdigest()[:20]
        stats.append(
            dict(
                i=i,
                eq=eq,
                local_a=len(local_a),
                local_r=len(local_r),
                full_child=len(aa),
                full_ref=len(rr),
                opposite_ref=sum(len(match(i, x, "R")) for x in PP if x != p)
                if p != "."
                else ".",
                parent_alt20=phits(i, "A", 20000),
                parent_alt8=phits(i, "A", 8000),
                parent_alt2=phits(i, "A", 2000),
                full_left=span[0],
                full_right=span[1],
                full_min=min(span),
            )
        )
    write("context.tsv", stats)
    write("placements.tsv", placed)


if __name__ == "__main__":
    main()
