from settings import workers

"""Read-level structure audit. No truth input. Never interpret non-observation as parent exclusion."""
from discover10 import *
from collections import Counter
import edlib, math


def rc(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def tsv(p):
    with open(p) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(p, rows):
    if not rows:
        Path(p).write_text("")
        return
    with open(p + ".tmp", "w") as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    Path(p + ".tmp").replace(p)


def build(c):
    d = dirs[c]
    cc, pp = files(d)
    ctgs = dict(seqs(cc + pp))
    tasks = []
    for i, z in enumerate(calls, 2):
        if z["chrom"] != c:
            continue
        lo, hi, p, q, delta = [
            int(z[k]) for k in ("low", "high", "par_low", "par_high", "delta")
        ]
        ch = ctgs[z["child"]][lo - 3000 : hi + max(delta, 0) + 3000]
        pa = ctgs[z["parent"]][p - 3000 : q + max(-delta, 0) + 3000]
        if z["strand"] == "-":
            pa = rc(pa)
        assert (
            ch[:3000] == pa[:3000]
            and ch[-3000:] == pa[-3000:]
            and len(ch) - len(pa) == delta
        )
        tasks.append((i, z["sample"], ch, pa))
    return tasks


def anchors(x):
    return [
        (x[3000 - h : 3121 - h], x[len(x) - 3121 + h : len(x) - 3000 + h], h)
        for h in [3000, 1500, 650]
    ]


def score(s, model):
    ch, pa, pairs = model
    labels = set()
    for left, right, h in pairs:
        u = s.find(left)
        v = s.find(right)
        if u < 0 or v <= u or s.find(left, u + 1) >= 0 or s.find(right, v + 1) >= 0:
            continue
        q = s[u : v + 121]
        cap = math.ceil(0.01 * len(q))
        margin = max(5, math.ceil(0.0005 * len(q)))
        ds = []
        for seq in [ch, pa]:
            t = seq[3000 - h : len(seq) - 3000 + h]
            d = (
                edlib.align(q, t, k=cap + margin)["editDistance"]
                if abs(len(q) - len(t)) <= cap + margin
                else -1
            )
            ds.append(d if d >= 0 else cap + margin + 1)
        if min(ds) <= cap and abs(ds[0] - ds[1]) >= margin:
            labels.add("ALT" if ds[0] < ds[1] else "REF")
    return labels


def run(job):
    c, s = job
    d = dirs[c]
    models = {
        i: (ch, pa, anchors(ch))
        for i, k, ch, pa in allmodels[c]
        if k == s or s in [PARENTS[0], PARENTS[1]]
    }
    path = d / "reads" / s / "reads.fastq.gz"
    by = defaultdict(lambda: defaultdict(set))
    n = 0
    with sp.Popen(
        [Path(__file__).with_name("probes"), path],
        stdin=sp.PIPE,
        stdout=sp.PIPE,
        text=True,
    ) as p:
        for i, (_, _, pairs) in models.items():
            for l, r, h in pairs:
                for j, probe in [(i, l), (-i, rc(l))]:
                    print(j, 1, probe, file=p.stdin)
                for j, probe in [(i, r), (-i, rc(r))]:
                    print(j, 2, probe, file=p.stdin)
        p.stdin.close()
        for line in p.stdout:
            ids, name, read = line.rstrip().split("\t")
            zmw = "/".join(name.split("/")[:2])
            n += 1
            for idx in map(int, ids.split()):
                v = score(read if idx > 0 else rc(read), models[abs(idx)])
                if v:
                    by[abs(idx)][zmw].update(v)
        assert p.wait() == 0
    rows = []
    for i in models:
        cts = Counter(next(iter(v)) if len(v) == 1 else "AMB" for v in by[i].values())
        rows.append(
            dict(line=i, sample=s, ALT=cts["ALT"], REF=cts["REF"], conflict=cts["AMB"])
        )
    print(c, s, n, len(rows), flush=True)
    return rows


if __name__ == "__main__":
    assert (
        hashlib.sha256(Path("discovery.tsv").read_bytes()).hexdigest()
        == json.loads(Path("discovery.json").read_text())["sha"]
    )
    calls = tsv("discovery.tsv")
    chroms = sorted({r["chrom"] for r in calls})
    allmodels = {c: build(c) for c in chroms}
    jobs = [
        (c, s)
        for c in chroms
        for s in sorted(
            {z["sample"] for z in calls if z["chrom"] == c} | {PARENTS[0], PARENTS[1]}
        )
    ]
    with get_context("fork").Pool(workers(min(32, max(1, len(jobs))))) as pool:
        rows = [r for data in pool.map(run, jobs) for r in data]
    assert len(rows) == 3 * len(calls)
    write("support.tsv", rows)
    scores = {(r["line"], r["sample"]): r for r in rows}
    out = []
    for i, z in enumerate(calls, 2):
        child = scores[i, z["sample"]]
        fa = scores[i, PARENTS[0]]
        mo = scores[i, PARENTS[1]]
        parent = fa if z["parent"].startswith(PARENTS[0] + ".") else mo
        out.append(
            dict(
                line=i,
                sample=z["sample"],
                chrom=z["chrom"],
                delta=z["delta"],
                child_alt=child["ALT"],
                child_ref=child["REF"],
                paired_ref=parent["REF"],
                father_alt=fa["ALT"],
                father_ref=fa["REF"],
                mother_alt=mo["ALT"],
                mother_ref=mo["REF"],
                alt_assembly=int(z["contiguous_parent"] != "."),
                call="UNRESOLVED",
            )
        )
    write("trio.tsv", out)
    print("complete", len(out), flush=True)
