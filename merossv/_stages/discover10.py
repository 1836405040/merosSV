from settings import workers
from settings import KIDS, PP, PARENTS, full, seed_offset

"""Assembly-only regional screen on archived sample/chromosome panel. No truth sequences or coordinates."""
from pathlib import Path
import csv, subprocess as sp, hashlib, json, pysam, sys
from collections import defaultdict
from multiprocessing import get_context

panel = Path("..").resolve()

dirs = {
    c: panel / "panel" / c
    for c in json.loads((panel / "panel.json").read_text())["usable"]
}
kids = set(KIDS)


def files(d):
    m = json.loads((d / "discovery_manifest.json").read_text())
    return [r for r in m["child_haplotypes"] if r["sample"] in kids], m[
        "parent_haplotypes"
    ]


def seqs(rows):
    for row in rows:
        with pysam.FastxFile(row["fasta"]) as f:
            for r in f:
                if len(r.sequence) >= 8000:
                    yield r.name, r.sequence.upper()


def scan(job):
    chrom, kid = job
    cc, pp = files(dirs[chrom])
    out = []
    parents = []
    for name, s in seqs(pp):
        parents.extend(
            [
                (name, "+", s),
                (name, "-", s.translate(str.maketrans("ACGT", "TGCA"))[::-1]),
            ]
        )
    panel = "".join(s + "\n" for _, _, s in parents)
    for cname, child in seqs([x for x in cc if x["sample"] == kid]):
        r = sp.check_output(
            [Path(__file__).with_name("blocks")], input=(child + "\n" + panel).encode()
        )
        matches = defaultdict(list)
        for line in r.splitlines():
            i, a, b, d = map(int, line.split())
            matches[i].append((a, b, d))
        for i, blocks in matches.items():
            pname, strand, par = parents[i]
            for a, b, d in blocks:
                for u, v, f in blocks:
                    delta = d - f
                    if not 50 <= abs(delta) <= 100000:
                        continue
                    ins = max(0, delta)
                    de = max(0, -delta)
                    low = max(u - ins, a + 8000)
                    high = min(b, v - ins - 8000)
                    if high < low:
                        continue
                    x = low
                    y = x + d
                    n = len(par)
                    if child[x : x + ins].strip("ACGT") or par[y : y + de].strip(
                        "ACGT"
                    ):
                        continue
                    assert (
                        child[x - 8000 : x] + child[x + ins : x + ins + 8000]
                        == par[y - 8000 : y] + par[y + de : y + de + 8000]
                    )
                    # Continuous exact background in any parental assembly is evidence of an alternative, not a genotype.
                    alt = {
                        parents[h][0]
                        for h, arr in matches.items()
                        if any(
                            l <= low - 8000 and t >= high + ins + 8000
                            for l, t, _ in arr
                        )
                    }
                    out.append(
                        dict(
                            chrom=chrom,
                            sample=kid,
                            child=cname,
                            parent=pname,
                            strand=strand,
                            delta=delta,
                            low=low,
                            high=high,
                            par_low=y if strand == "+" else n - (high + d + de),
                            par_high=high + d if strand == "+" else n - y - de,
                            left_block=b - a,
                            right_block=v - u,
                            contiguous_parent=",".join(sorted(alt)) or ".",
                        )
                    )
    print(chrom, kid, len(out), flush=True)
    return out


if __name__ == "__main__":
    jobs = [
        (c, k)
        for c, d in dirs.items()
        for k in sorted({r["sample"] for r in files(d)[0]})
    ]
    with get_context("fork").Pool(workers(min(32, max(1, len(jobs))))) as pool:
        rows = [q for g in pool.map(scan, jobs) for q in g]
    path = Path("discovery.tsv")
    with path.open("w") as f:
        w = csv.DictWriter(
            f,
            "chrom sample child parent strand delta low high par_low par_high left_block right_block contiguous_parent".split(),
            delimiter="\t",
            lineterminator="\n",
        )
        w.writeheader()
        w.writerows(rows)

    def digest(p):
        return hashlib.sha256(Path(p).read_bytes()).hexdigest()

    Path("discovery.json").write_text(
        json.dumps(
            dict(
                archive_panel=jobs,
                rows=len(rows),
                flank=8000,
                minimum=50,
                maximum=100000,
                sha=digest(path),
                code=digest(__file__),
                blocks=digest(Path(__file__).with_name("blocks.cpp")),
            ),
            indent=2,
        )
    )
