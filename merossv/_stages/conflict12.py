from settings import workers
from compete12 import *


def assess(job):
    c, s = job
    d = dirs[c]
    path = d / "reads" / s / "reads.fastq.gz"
    db = model(c)
    probes = {}
    for i, k in index.items():
        if (
            i not in db
            or k not in rank
            or rank[k]["tier"] != "PROBE_CONFLICT"
            or int(rank[k]["child_alt"]) < 2
        ):
            continue
        ch, bg = [x[PAD - 3000 : len(x) - PAD + 3000] for x in db[i][1:3]]
        probes[int(i)] = ch, bg, anchors(ch)
    if not probes:
        return []
    good = defaultdict(set)
    seqs0 = {}
    with sp.Popen(
        [Path(src10).with_name("probes"), path],
        stdin=sp.PIPE,
        stdout=sp.PIPE,
        text=True,
    ) as p:
        for i, (_, _, pairs) in probes.items():
            for l, r, h in pairs:
                for j, probe in [(i, l), (-i, rc(l))]:
                    print(j, 1, probe, file=p.stdin)
                for j, probe in [(i, r), (-i, rc(r))]:
                    print(j, 2, probe, file=p.stdin)
        p.stdin.close()
        for line in p.stdout:
            ids, name, read = line.rstrip().split("\t")
            for j in map(int, ids.split()):
                q = read if j > 0 else rc(read)
                k = abs(j), "/".join(name.split("/")[:2])
                hits = score(q, probes[abs(j)])
                good[k].update(hits)
                if "ALT" in hits:
                    seqs0[k] = q
        assert p.wait() == 0
    cc, pp = files(dirs[c])
    seq = dict(seqs(x for x in pp if x["sample"] == s))
    file = Path(f"maps/{c}.{s}.fa")
    if not file.exists():
        with file.open("w") as f:
            for name, t in seq.items():
                f.write(">" + name + "\n" + t + "\n")
    al = mappy.Aligner(str(file), preset="map-hifi", k=27, w=19, best_n=50, n_threads=1)
    assert al
    out = []
    for (i, mid), vs in good.items():
        if vs != {"ALT"}:
            continue
        q = seqs0[i, mid]
        t = db[str(i)][1]
        cap = math.floor(0.01 * len(q))
        margin = max(5, math.ceil(0.0005 * len(q)))
        da = edlib.align(q, t, mode="HW")["editDistance"]
        best = 10**9
        place = "."
        for h in al.map(q):
            if h.q_en - h.q_st < 0.8 * len(q):
                continue
            start = h.r_st - (h.q_st if h.strand == 1 else len(q) - h.q_en)
            pad = cap * 2 + 100
            lo = max(0, start - pad)
            z = edlib.align(
                q if h.strand == 1 else rc(q),
                seq[h.ctg][lo : start + len(q) + pad],
                mode="HW",
                task="locations",
                k=cap,
            )
            if 0 <= z["editDistance"] < best:
                best = z["editDistance"]
                place = h.ctg + "@" + str(lo + z["locations"][0][0])
        out.append(
            dict(
                i=i,
                parent=s,
                read_hash=hashlib.sha256(mid.encode()).hexdigest()[:20],
                bp=len(q),
                target_ed=da,
                regional_ed=best if best <= cap else ".",
                best=place,
                better_other=int(best <= cap and da - best >= margin),
            )
        )
    return out


if __name__ == "__main__":
    with get_context("fork").Pool(workers(12)) as p:
        ans = [
            v
            for block in p.map(assess, [(c, s) for c in chroms for s in PARENTS])
            for v in block
        ]
    for i, k in index.items():
        if (
            k in rank
            and rank[k]["tier"] == "PROBE_CONFLICT"
            and int(rank[k]["child_alt"]) >= 2
        ):
            assert sum(str(r["i"]) == i for r in ans) == int(
                rank[k]["prior_parent_alt"]
            )
    write("conflict.tsv", ans)
    print(Counter((r["i"], r["better_other"]) for r in ans))
