from settings import workers
from family12 import *
from concurrent.futures import ThreadPoolExecutor
import gzip

V12 = Path("../native12_v12")
X = Path(__file__).resolve().parent
current = {r["i"]: r for r in tsv(V12 / "final.tsv")}
assert len(current) == len(rank) and all(
    index[i] == q["group"] for i, q in current.items()
)


def prepare(c):
    cc, pp = files(dirs[c])
    ct = dict(seqs(cc))
    with open(c + ".queries", "w") as f:
        for i, q in current.items():
            if q["chrom"] != c:
                continue
            r = by[q["group"]][0]
            seq = ct[r["child"]]
            a = int(r["low"])
            b = int(r["high"]) + max(0, int(r["delta"]))
            print(i + ".L", seq[max(0, a - 100000) : a], file=f)
            print(i + ".R", seq[b : b + 100000], file=f)
    return [(c, r["sample"], str(r["hap"]), r["fasta"]) for r in pp]


def search(job):
    c, s, h, path = job
    dest = Path("seeds") / (c + "." + s + "." + h + ".gz")
    with (
        sp.Popen([X / "markers", c + ".queries", path], stdout=sp.PIPE) as proc,
        gzip.open(dest, "wb", compresslevel=1) as out,
    ):
        while block := proc.stdout.read(1024 * 1024):
            out.write(block)
        assert proc.wait() == 0
    return dest.name


if __name__ == "__main__":
    Path("seeds").mkdir(exist_ok=True)
    with get_context("fork").Pool(workers(7)) as p:
        jobs = [j for g in p.map(prepare, chroms) for j in g]
    with ThreadPoolExecutor(workers(24)) as p:
        print("complete", len(list(p.map(search, jobs))), flush=True)
