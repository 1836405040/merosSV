"""Blind chromosome consensus on child and source-parent contigs. Never use the initial label to break ties."""

from collections import Counter, defaultdict

from .common import dump, tab


def chain(hits):
    # A diagonal band allows indels between haplotype and reference.
    grouped = defaultdict(list)
    for x, c, y, o in hits:
        grouped[c, o].append((x, y * o))
    all_bins = len({x // 100000 for x, c, y, o in hits})
    options = []
    for (c, o), data in grouped.items():
        bins = defaultdict(list)
        for x, y in data:
            for offset in (0, 250000):
                bins[offset, (y - x + offset) // 500000].append((x, y))
        for pts in bins.values():
            ordered = []
            for x, y in sorted(pts):
                if not ordered or y > ordered[-1][1]:
                    ordered.append((x, y))
            if not ordered:
                continue
            n = len({x // 100000 for x, y in ordered})
            span = ordered[-1][0] - ordered[0][0]
            options.append((n, span, len(ordered), c, o))
    if not options:
        return (".", 0, 0, 0, 0, 0, 0)
    n, span, k, c, o = max(options)
    runner = max([v[0] for v in options if v[3] != c], default=0)
    strong = n >= 12 and span >= 2000000 and n >= 0.70 * all_bins and n >= 3 * runner
    return (c if strong else ".", o, n, span, k, all_bins, runner)


def run(d):
    hits = defaultdict(list)
    for r in tab(d / "unique.tsv"):
        hits[r["contig_id"]].append(
            (int(r["x"]), r["chrom"], int(r["y"]), int(r["strand"]))
        )
    out = []
    for r in tab(d / "sites.tsv"):
        x = int(r["pos"])
        calls = set()
        for sign, side in [(1, "right"), (-1, "left")]:
            h = [
                z
                for z in hits[r["contig_id"]]
                if 150000 <= sign * (z[0] - x) <= 20000000
            ]
            v = chain(h)
            for k, m in zip(
                [
                    "label",
                    "strand",
                    "bins",
                    "span",
                    "markers",
                    "total_bins",
                    "rival_bins",
                ],
                v,
            ):
                r[side + "_" + k] = m
            if v[0] != ".":
                calls.add(v[:2])
        r["anchor_chr"] = (
            next(iter(calls))[0] if len(calls) == 1 else "SPLIT" if calls else "."
        )
        r["support_sides"] = int(r["left_label"] != ".") + int(r["right_label"] != ".")
        out.append(r)
    dump(d / "assignment.tsv", out)
    print(Counter((r["role"], r["support_sides"]) for r in out))
