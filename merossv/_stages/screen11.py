from settings import workers

"""Archive screen. Never reads event identities, truth positions or truth haplotypes."""
from support10 import *

V = Path("../native12_v10")


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def measure(job):
    c, rows = job
    cc, pp = files(dirs[c])
    ctgs = dict(seqs(cc + pp))
    out = {}
    for i, r in rows:
        lo, hi, p, q, d = map(
            int, [r[k] for k in ("low", "high", "par_low", "par_high", "delta")]
        )
        ch = ctgs[r["child"]]
        pa = ctgs[r["parent"]]
        if r["strand"] == "-":
            p, q = len(pa) - q - max(-d, 0), len(pa) - p - max(-d, 0)
            pa = rc(pa)
        L, R = hi + max(0, d), q + max(0, -d)

        def span(u, v):
            if u == v:
                return len(u)
            return next(
                (j for j, (x, y) in enumerate(zip(u, v)) if x != y), min(len(u), len(v))
            )

        a = span(ch[max(0, lo - 100000) : lo][::-1], pa[max(0, p - 100000) : p][::-1])
        b = span(ch[L : L + 100000], pa[R : R + 100000])
        out[i] = (a, b)
    return out


def load():
    out = []
    dr = tsv(V / "discovery.tsv")
    jobs = defaultdict(list)
    for i, r in enumerate(dr, 2):
        jobs[r["chrom"]].append((i, r))
    with get_context("fork").Pool(workers(min(32, max(1, len(jobs))))) as pool:
        spans = {
            i: v for data in pool.map(measure, jobs.items()) for i, v in data.items()
        }
    for i, (r, t) in enumerate(zip(dr, tsv(V / "trio.tsv"), strict=True), 2):
        assert int(t["line"]) == i and all(
            r[k] == t[k] for k in ["sample", "chrom", "delta"]
        )
        a, b = spans[i]
        assert min(a, b) >= 8000
        stage = (
            "SHARED_ASSEMBLY"
            if t["alt_assembly"] == "1"
            else "SHORT_CONTEXT"
            if min(a, b) < 20000
            else "REVIEW"
        )
        # Group only identical child contig and interval, including signed size. Keep all parent alternatives.
        key = "|".join(r[k] for k in ["chrom", "child", "low", "high", "delta"])
        out.append(
            dict(r, **t, group=key, left=a, right=b, flank=min(a, b), stage=stage)
        )
    return out


def group(rs):
    by = defaultdict(list)
    for r in rs:
        by[r["group"]].append(r)
    return by


def grouped(rs):
    out = []
    for k, paths in group(rs).items():
        r = paths[0]
        out.append(
            dict(
                group=k,
                sample=r["sample"],
                chrom=r["chrom"],
                delta=r["delta"],
                low=r["low"],
                high=r["high"],
                lines=",".join(p["line"] for p in paths),
                best_min_flank=max(p["flank"] for p in paths),
                paths=len(paths),
                parents=",".join(sorted({p["parent"].split(".")[0] for p in paths})),
                prior_child_alt=max(int(p["child_alt"]) for p in paths),
                prior_paired_ref=max(int(p["paired_ref"]) for p in paths),
                prior_parent_alt=max(
                    int(p["father_alt"]) + int(p["mother_alt"]) for p in paths
                ),
                call="UNRESOLVED",
            )
        )
    return out


if __name__ == "__main__":
    rows = load()
    # Keep distinct parental sequences even for identical child coordinates.
    multi = group([r for r in rows if r["flank"] >= 20000])
    for chrom in sorted({v[0]["chrom"] for v in multi.values() if len(v) > 1}):
        parental = dict(seqs(files(dirs[chrom])[1]))
        for key, items in multi.items():
            if len(items) < 2 or items[0]["chrom"] != chrom:
                continue
            signatures = defaultdict(list)
            for r in items:
                lo, hi, d = (int(r[k]) for k in ("par_low", "par_high", "delta"))
                seq = parental[r["parent"]][lo - 20000 : hi + max(-d, 0) + 20000]
                oriented = seq if r["strand"] == "+" else rc(seq)
                signatures[hashlib.sha256(oriented.encode()).hexdigest()].append(r)
            if len(signatures) > 1:
                for signature, part in signatures.items():
                    for r in part:
                        r["group"] = key + "|ref=" + signature
    kept = [r for r in rows if r["stage"] == "REVIEW"]
    write("ledger.tsv", rows)
    write("pairs.tsv", kept)
    write("groups.tsv", grouped(kept))
    conf = dict(
        script=sha(__file__),
        source=sha(V / "discovery.tsv"),
        ledger=sha("ledger.tsv"),
        pairs=sha("pairs.tsv"),
        groups=sha("groups.tsv"),
        stage_counts=dict(Counter(r["stage"] for r in rows)),
        group_n=len(group(kept)),
        floor=20000,
        development=True,
    )
    Path("freeze.json").write_text(json.dumps(conf, indent=2))
    print(conf)
