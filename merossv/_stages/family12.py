from settings import workers
from unified11 import *
import unified11 as u
import pickle
from concurrent.futures import ThreadPoolExecutor

J = Path("../native12_v11")
assert sha(J / "ranked.tsv") == json.loads((J / "decision.json").read_text())["sha"]
rows = [r for r in tsv(J / "ledger.tsv") if int(r["flank"]) >= 20000]
rank = {r["group"]: r for r in tsv(J / "ranked.tsv")}
by = group(rows)
index = {r[0]["line"]: k for k, r in by.items()}
chroms = sorted(set(r["chrom"] for r in rows))
W = Path(__file__).resolve().parent


def prep(c):
    u.kept = [r for r in rows if r["chrom"] == c]
    db = setup(c)
    data = {i: db[k] for i, k in index.items() if k in db}
    with open(c + ".pkl", "wb") as fp:
        pickle.dump(data, fp)
    with open(c + ".query", "w") as fp:
        for i, (sample, a, b, sides, sig) in data.items():
            for typ, x in [("A", a), ("R", b)]:
                for f in [2000, 8000, 20000]:
                    t = x[PAD - f : len(x) - PAD + f]
                    for strand, s in [("+", t), ("-", rc(t))]:
                        print(f"{i}.{typ}.{f}.{strand}", s, file=fp)
    return len(data)


def search(arg):
    key, query, fileset = arg
    d = Path("hits")
    d.mkdir(exist_ok=True)
    with open(d / (key + ".tsv"), "w") as f:
        sp.run([W / "find", query, *fileset], stdout=f, check=True)
    print("mapped", key, flush=True)


def model(c):
    with open(c + ".pkl", "rb") as fp:
        return pickle.load(fp)


if __name__ == "__main__":
    with get_context("fork").Pool(workers(7)) as p:
        assert sum(p.map(prep, chroms)) == len(index)
    with open("combined.query", "w") as f:
        for c in chroms:
            f.write(Path(c + ".query").read_text())
    tasks = []
    for c in chroms:
        cc, pp = files(dirs[c])
        for s in sorted({x["sample"] for x in cc + pp}):
            tasks.append(
                (
                    c + "." + s,
                    c + ".query",
                    [x["fasta"] for x in cc + pp if x["sample"] == s],
                )
            )
    for s in sorted(kids):
        for h in [1, 2]:
            tasks.append((f"check.{s}.{h}", "combined.query", [full(s, h)]))
    Path("hit_count").write_text(str(len(tasks)))
    with ThreadPoolExecutor(workers(24)) as p:
        list(p.map(search, tasks))
    print("complete", len(tasks), len(index), flush=True)
