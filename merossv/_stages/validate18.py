from settings import workers
from bridge18 import *
import edlib, mappy

assert Path("bridge.ok").exists()


def run(job):
    c, s = job
    pool = defaultdict(list)
    out = []
    db = pickle.loads((W / (c + ".pkl")).read_bytes())
    for l in (Path("parts") / f"{c}.{s}.tsv").open():
        i, s0, m, h = l.split()
        if h == "2" or s0 != s:
            continue
        pool[m].append((i, h))
    if not pool:
        return []
    fn = W / "maps" / f"{c}.{s}.fa"
    seq = {r.name: r.sequence.upper() for r in pysam.FastxFile(str(fn))}
    mapper = mappy.Aligner(
        str(fn), preset="map-hifi", k=27, w=19, best_n=50, n_threads=1
    )
    assert mapper
    with pysam.FastxFile(str(V / "panel" / c / "reads" / s / "reads.fastq.gz")) as fq:
        for read in fq:
            mid = hashlib.sha256(
                "/".join(read.name.split("/")[:2]).encode()
            ).hexdigest()[:20]
            if mid not in pool:
                continue
            q = read.sequence.upper()
            cap = len(q) // 100
            for i, h in pool.pop(mid):
                a, b = db[i][1:3]
                alts = []
                for v in (q, rc(q)):
                    z = edlib.align(v, a, mode="HW", task="locations", k=cap)
                    if z["editDistance"] >= 0:
                        alts.append((z["editDistance"], v, z["locations"]))
                if not alts:
                    continue
                d, v, loc = min(alts)
                if len(loc) != 1:
                    continue
                u, w = loc[0]
                l = int(h) & 1 and u <= 19900
                r = int(h) & 4 and w + 1 >= len(a) - 19900
                if not (l or r):
                    continue
                dif = edlib.align(v, b, mode="HW", k=d + 10)["editDistance"]
                if dif < 0:
                    dif = d + 11
                if dif - d < 2:
                    continue
                hits = list(mapper.map(v))
                if len(hits) >= 50:
                    continue
                matches = set()
                for x in hits:
                    if x.q_en - x.q_st < 0.8 * len(v):
                        continue
                    start = x.r_st - (x.q_st if x.strand == 1 else len(v) - x.q_en)
                    lo = max(0, start - 2 * d - 200)
                    z = edlib.align(
                        v if x.strand == 1 else rc(v),
                        seq[x.ctg][lo : start + len(v) + 2 * d + 200],
                        mode="HW",
                        task="locations",
                        k=d + 1,
                    )
                    if z["editDistance"] < 0:
                        continue
                    for j, k in z["locations"]:
                        matches.add((x.ctg, x.strand, lo + j))
                anchors = local[i, s, "A", 20000]

                def on_target(ctg, strand, pos):
                    return any(
                        n == ctg
                        and (strand == 1) == (o == "+")
                        and abs(pos - (x + (u if o == "+" else len(a) - 1 - w))) <= 15
                        for _, n, x, o in anchors
                    )

                state = (
                    "unseen"
                    if not matches
                    else "rival"
                    if not all(on_target(*m) for m in matches)
                    else "local"
                )
                out.append(
                    dict(
                        i=i,
                        sample=s,
                        mol=mid,
                        left=int(bool(l)),
                        right=int(bool(r)),
                        margin=dif - d,
                        start=u,
                        end=w + 1,
                        state=state,
                    )
                )
    print(c, s, len(out), flush=True)
    return out


if __name__ == "__main__":
    local = parse(
        [
            (f, f.stem.split(".")[1], f.stem.split(".")[0])
            for f in (W / "hits").glob("*.tsv")
            if not f.name.startswith("check.")
        ]
    )
    jobs = json.loads(Path("jobs.json").read_text())
    # Parent candidate flags are evaluated separately using all paired markers.
    jobs = [j for j in jobs if j[1] in KIDS]
    with get_context("fork").Pool(workers(64)) as p:
        out = [r for block in p.map(run, jobs, chunksize=1) for r in block]
    write("validated.tsv", out)
    print("complete", len(out))
