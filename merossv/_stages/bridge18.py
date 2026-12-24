from settings import workers
from paths17 import *
from multiprocessing import get_context
import subprocess as sp

S = Path(__file__).resolve().parent
T = O.parent / "native12_v17"
base = rows(T / "path_evidence.tsv")
meta = {r["i"]: r for r in base}
for r in rows(U / "controls.tsv"):
    if r["shared_control"] == "1":
        meta[r["i"]] = dict(sample=r["child"], chrom=r["chrom"], i=r["i"])


def setup(c):
    data = pickle.loads((W / (c + ".pkl")).read_bytes())
    signatures = {}
    details = []
    for i, (s, a, b, _, _) in data.items():
        if i not in meta:
            continue
        probes = []
        # Diagnostic exact words must be unique within ALT and absent from both orientations of REF.
        # A flank word need only be single-copy in ALT. Its matched offset supplies orientation.
        ra, rb = rc(a), rc(b)
        for side in (1, 4):
            for gap in range(100, 5500, 173):
                for k in (101, 251, 501):
                    x = 20000 - gap - k if side == 1 else len(a) - 20000 + gap
                    z = a[x : x + k]
                    if a.find(z) == x and a.find(z, x + 1) < 0 and z not in ra:
                        probes.append((side, x, z))
                        break
        core = []
        for k in (151, 301, 601, 1201):
            for x in range(20000 - k + 1, len(a) - 20000, max(43, k // 3)):
                z = a[x : x + k]
                if (
                    z in b
                    or z in rb
                    or z in ra
                    or a.find(z) != x
                    or a.find(z, x + 1) >= 0
                ):
                    continue
                if any(abs(x + k // 2 - (p + len(t) // 2)) < 100 for _, p, t in core):
                    continue
                core.append((2, x, z))
                if len(core) >= 32:
                    break
            if len(core) >= 32:
                break
        counts = Counter(x[0] for x in probes + core)
        details.append(
            dict(i=i, c=c, s=s, core=counts[2], left=counts[1], right=counts[4])
        )
        if core:
            signatures[i] = (s, probes + core)
    return c, signatures, details


def check(job):
    c, s = job
    dest = Path("parts") / f"{c}.{s}.tsv"
    path = V / "panel" / c / "reads" / s / "reads.fastq.gz"
    calls = defaultdict(int)
    with sp.Popen([S / "bridge", path], stdin=sp.PIPE, stdout=sp.PIPE, text=True) as p:
        for i, (kid, zs) in sig[c].items():
            if s != kid and s not in PP:
                continue
            for h, x, z in zs:
                print(i, 1, h, x, z, file=p.stdin)
                print(i, -1, h, x, rc(z), file=p.stdin)
        p.stdin.close()
        for line in p.stdout:
            i, name, bits = line.rstrip().split("\t")
            mid = hashlib.sha256("/".join(name.split("/")[:2]).encode()).hexdigest()[
                :20
            ]
            calls[i, mid] |= int(bits)
        assert p.wait() == 0
    with dest.open("w") as out:
        for (i, m), f in sorted(calls.items()):
            print(i, s, m, f, sep="\t", file=out)
    print("done", c, s, len(calls), flush=True)


if __name__ == "__main__":
    Path("parts").mkdir(exist_ok=True)
    with get_context("fork").Pool(workers(23)) as p:
        res = p.map(setup, sorted({r["chrom"] for r in meta.values()}))
    sig = {c: q for c, q, _ in res}
    write("marker_stats.tsv", [r for c, q, d in res for r in d])
    jobs = sorted(
        {(c, s) for c, q in sig.items() for kid, _ in q.values() for s in (kid, *PP)}
    )
    Path("jobs.json").write_text(json.dumps(jobs))
    with get_context("fork").Pool(workers(64)) as p:
        p.map(check, jobs, chunksize=1)
    Path("bridge.ok").touch()
