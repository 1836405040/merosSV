from bridge18 import *
import edlib

fa = {
    (k.split(".")[0], k[-1]): Path(f)
    for f, k in json.loads((T / "parent.json").read_text())["files"]
}
fa.update({(s, h): full(s, h) for s in KIDS for h in ("1", "2")})
fs = parse(
    [
        (T / f"{s}.hap{h}.tsv" if s in PP else W / "hits" / f"check.{s}.{h}.tsv", s, h)
        for s, h in fa
    ]
)
data = {
    i: m
    for f in W.glob("*.pkl")
    for i, m in pickle.loads(f.read_bytes()).items()
    if i in meta
}


def main():
    cache = {k: pysam.FastaFile(str(f)) for k, f in fa.items()}

    def flanks(s, hit, q):
        h, k, x, o = hit
        g = cache[s, h]
        a = max(x - 500000, 0)
        y = g.fetch(k, a, x + len(q) + 500000).upper()
        u, v = y[: x - a], y[x - a + len(q) :]
        return (u[::-1], v) if o == "+" else (rc(v)[::-1], rc(u))

    def span(a, b):
        l, h = 0, min(len(a), len(b))
        while l < h:
            j = (l + h + 1) // 2
            if a[:j] == b[:j]:
                l = j
            else:
                h = j - 1
        return l + 20000

    anchors = defaultdict(list)
    table = []
    for r in base:
        i = r["i"]
        s, a, b, _, _ = data[i]
        p = r["source"]
        hits = fs[i, s, "A", 20000]
        prs = fs[i, p, "R", 20000]
        if len(hits) != 1:
            continue
        hit = next(iter(hits))
        h, k, x, o = hit
        anchors[s, h, k].append((i, x, o))
        if len(prs) < 2:
            continue
        outer = flanks(s, hit, a)
        for other in sorted(prs):
            l, u = [span(j, t) for j, t in zip(outer, flanks(p, other, b))]
            table.append(
                dict(
                    i=i,
                    parent=p,
                    hap=other[0],
                    ctg=other[1],
                    pos=other[2],
                    left=l,
                    right=u,
                )
            )
    write("copies.tsv", table)


if __name__ == "__main__":
    main()
