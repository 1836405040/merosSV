from settings import workers
from family12 import *


# Apply the same V11 molecule assay to parent-shared controls, keeping read identities for paired replay.
def scan(job):
    c, s = job
    d = dirs[c]
    db = {int(i): m for i, m in model(c).items() if s in PARENTS or s == m[0]}
    path = d / "reads" / s / "reads.fastq.gz"
    by = defaultdict(lambda: defaultdict(set))
    good = {}
    n = 0
    with sp.Popen(
        [Path(src10).with_name("probes"), path],
        stdin=sp.PIPE,
        stdout=sp.PIPE,
        text=True,
    ) as proc:
        for i, m in db.items():
            if min(map(len, m[3])) < 2:
                continue
            for h, side in enumerate(m[3], 1):
                for z in side:
                    print(i, h, z, file=proc.stdin)
                    print(-i, h, rc(z), file=proc.stdin)
        proc.stdin.close()
        for line in proc.stdout:
            ids, name, seq = line.rstrip().split("\t")
            n += 1
            mid = "/".join(name.split("/")[:2])
            for x in map(int, ids.split()):
                i = abs(x)
                read = seq if x > 0 else rc(seq)
                v = labels(read, db[i])
                if v:
                    by[i][mid].add(v)
                if v in ("REF", "ALT"):
                    good[i, mid, v] = read
        assert proc.wait() == 0
    data = []
    saved = []
    for i, m in db.items():
        ct = Counter()
        for mid, vs in by[i].items():
            v = next(iter(vs)) if len(vs) == 1 else "AMB"
            ct[v] += 1
            if v != "AMB":
                saved.append((str(i), s, mid, v, good[i, mid, v]))
        data.append(dict(i=i, sample=s, alt=ct["ALT"], ref=ct["REF"], amb=ct["AMB"]))
    with open(f"reads/{c}.{s}.pkl", "wb") as f:
        pickle.dump(saved, f)
    write(f"reads/{c}.{s}.tsv", data)
    print(c, s, len(db), n, len(saved), flush=True)
    return data


if __name__ == "__main__":
    Path("reads").mkdir(exist_ok=True)
    jobs = [
        (c, s)
        for c in chroms
        for s in sorted({r["sample"] for r in rows if r["chrom"] == c} | set(PARENTS))
    ]
    with get_context("fork").Pool(workers(min(32, max(1, len(jobs))))) as p:
        ans = [v for block in p.map(scan, jobs) for v in block]
    assert len(ans) == 3 * len(index)
    write("observed.tsv", ans)
    print("COMPLETE", len(ans), flush=True)
