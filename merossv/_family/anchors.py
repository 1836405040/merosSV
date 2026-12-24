"""Project assembled candidate flanks using exact unique CHM13 markers. No truth input."""

import subprocess as sp
from collections import Counter, defaultdict

import pysam

from .common import cfg, dump, rc

STEP = 16384
MAX = 20000000


def index(root, out, collect):
    runs = [("family", "regional", root)]
    fas = {}
    points = defaultdict(set)
    rows = []
    refs = set()
    for n, arm, run in runs:
        config = cfg(run)
        refs.add(config["reference"])
        for s, f in config["assemblies"].items():
            fas[s] = f
        for r in collect(run, n, arm):
            s, h, k, x = r["site"]
            points[s, h, k].add(x)
            rows.append(r)
    assert len(refs) == 1
    ids = {k: i for i, k in enumerate(sorted(points))}
    for r in rows:
        r["contig_id"] = ids[r.pop("site")[:3]]
    dump(out / "sites.tsv", rows)
    seen = {}
    counts = Counter()
    words = []
    sites = []
    for key, positions in sorted(points.items()):
        s, h, k = key
        with pysam.FastaFile(fas[s][h - 1]) as fa:
            size = fa.get_reference_length(k)
            starts = set()
            for x in positions:
                starts.update(
                    range(
                        max(0, (x - MAX) // STEP * STEP), min(x + MAX, size - 511), STEP
                    )
                )
            for start in sorted(starts):
                w = fa.fetch(k, start, start + 512).upper()
                if (
                    set(w) != set("ACGT")
                    or len({w[z : z + 13] for z in range(0, 500, 8)}) < 40
                ):
                    continue
                rev = rc(w)
                z = min(w, rev)
                if z not in seen:
                    seen[z] = len(words)
                    words.append(z)
                i = seen[z]
                counts[s, h, i] += 1
                sites.append((ids[key], start, i, 1 if w == z else -1, s, h))
    print("contigs", len(points), "sites", len(rows), "markers", len(words), flush=True)
    with (out / "anchors.query").open("w") as f:
        for i, w in enumerate(words):
            print(str(i) + "+", w, file=f)
            print(str(i) + "-", rc(w), file=f)
    if not words:
        dump(out / "unique.tsv", [], ["contig_id", "x", "chrom", "y", "strand"])
        return
    coords = {}
    with sp.Popen(
        [runs[0][-1] / "workers/find", out / "anchors.query", refs.pop()],
        stdout=sp.PIPE,
        text=True,
    ) as proc:
        for line in proc.stdout:
            label, c, y = line.split()
            i = int(label[:-1])
            coords[i] = (
                None if i in coords else (c, int(y), 1 if label[-1] == "+" else -1)
            )
        if proc.wait():
            raise RuntimeError("Anchor search failed")
    hits = []
    for contig, x, i, o, s, h in sites:
        if counts[s, h, i] != 1 or not coords.get(i):
            continue
        c, y, d = coords[i]
        hits.append({"contig_id": contig, "x": x, "chrom": c, "y": y, "strand": d * o})
    dump(out / "unique.tsv", hits, ["contig_id", "x", "chrom", "y", "strand"])
    print("unique hits", len(hits), flush=True)
