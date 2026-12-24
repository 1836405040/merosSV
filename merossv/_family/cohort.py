"""Score every candidate with the same per-trio model, without sharing child reads."""

from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from multiprocessing import get_context

from . import anchors as ja
from . import compete
from . import reads as fr
from . import tiles as ft
from .assign import run
from .common import cfg, dump, rc


def collect(root, cohort, arm):
    for i, r in rows.items():
        for role, s, loc in [
            ("A", r["sample"], r["child_pos"]),
            ("R", r["source"], r["source_pos"]),
        ]:
            h, c, a, b, _rev = loc.split(":")
            x = (int(a) + int(b)) // 2
            yield {
                "cohort": cohort,
                "arm": arm,
                "i": i,
                "unit": r["unit"],
                "region": r["origin"],
                "role": role,
                "sample": s,
                "hap": int(h),
                "ctg": c,
                "pos": x,
                "site": (s, int(h), c, x),
            }


def align_chrom():
    d = out / "chrom"
    d.mkdir()
    ja.index(root, d, collect)
    run(d)


def work(job):
    c, s = job
    selected = {
        c: {
            i: m
            for i, m in models[c].items()
            if s in (rows[i]["sample"], *conf["parents"])
        }
    }
    return ft.work(job, root, rows, selected)


def scan_reads(workers):
    jobs = [
        (c, s)
        for c in models
        for s in sorted(set(conf["parents"]) | {rows[i]["sample"] for i in models[c]})
    ]
    with get_context("fork").Pool(min(workers, 36)) as pool:
        reads = {
            k: v
            for block in pool.map(work, jobs, chunksize=1)
            for k, v in block.items()
        }
    ct = Counter((i, s, v) for (i, s, z), (v, q) in reads.items())
    for i, r in rows.items():
        kid = r["sample"]
        (other,) = set(conf["parents"]) - {r["source"]}
        for s, k, v in [
            (kid, "child_alt", "ALT"),
            (kid, "child_ref", "REF"),
            (r["source"], "parent_alt", "ALT"),
            (r["source"], "parent_ref", "REF"),
            (other, "other_alt", "ALT"),
        ]:
            r[k] = ct[i, s, v]
    dump(out / "counts.tsv", list(rows.values()))
    words = defaultdict(dict)
    entries = []
    for (i, s, z), (v, q) in sorted(reads.items()):
        if not rows[i]["frozen"] and (
            rows[i]["child_alt"] < 3 or rows[i]["parent_ref"] < 2
        ):
            continue
        ts = []
        for x in range(0, len(q) - 511, 512):
            t = q[x : x + 512]
            if "N" not in t:
                ts.append((x, words[s].setdefault(t, len(words[s]))))
        entries.append((i, s, z, v, q, ts))
    print("reads", len(reads), "for placement", len(entries), flush=True)
    d = out / "score"
    d.mkdir()
    for s in conf["assemblies"]:
        with (d / f"{s}.words").open("w") as f:
            for t, j in words[s].items():
                print(f"{j}+", t, file=f)
                print(f"{j}-", rc(t), file=f)
        if not words[s]:
            for h in (1, 2):
                (d / f"{s}.{h}.hits").touch()
    with ThreadPoolExecutor(min(workers, 10)) as pool:
        list(
            pool.map(
                ft.scan,
                [
                    (s, h, fa, root, d)
                    for s, ps in conf["assemblies"].items()
                    if words[s]
                    for h, fa in enumerate(ps, 1)
                ],
            )
        )
    return compete.place(root, d, rows, dict(models), entries, workers)


def score(base, directory, contexts, frozen, workers):
    global root, out, conf, rows, models
    root = base
    out = directory
    conf = cfg(root)
    models = defaultdict(dict)
    rows = {}
    for i, r in enumerate(contexts, 1):
        kid = r["unit"].split(".")[0]
        assert kid in conf["children"]
        old = frozen.get((r["unit"], r["source"]), "")
        if not old and min(int(r["left"]), int(r["right"])) < 6:
            continue
        if (
            not old
            and r["parents_alt"] != "."
            and any(
                max(map(int, t.split(":"))) >= 6 for t in r["parents_alt"].split(",")
            )
        ):
            continue
        a = fr.extend(conf, kid, r["child_pos"])
        b = fr.extend(conf, r["source"], r["source_pos"])
        if not a or not b:
            continue
        assert (
            a[12000:20000] == b[12000:20000]
            and a[-20000:-12000] == b[-20000:-12000]
            and len(a) - len(b) == int(r["delta"])
        )
        sides = fr.probes(a, b)
        models[r["chrom"]][i] = (r["unit"], a, b, sides, r["source"])
        rows[i] = dict(
            **r,
            idx=i,
            sample=kid,
            origin=r["chrom"],
            frozen=old,
            recruitment="one_side"
            if min(map(len, sides)) < 2 <= max(map(len, sides))
            else "both",
            call="UNRESOLVED",
        )
    print(
        "models",
        len(rows),
        "frozen",
        sum(bool(x["frozen"]) for x in rows.values()),
        flush=True,
    )

    if not rows:
        return [], []
    dump(out / "models.tsv", list(rows.values()))
    align_chrom()
    placed = scan_reads(workers)
    return list(rows.values()), placed
