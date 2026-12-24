from settings import workers
from compete12 import *
from collections import Counter

loc = positions()
assert len(list(Path("hits").glob("*.tsv"))) == int(Path("hit_count").read_text())
obs = {(q["i"], q["sample"]): q for q in tsv("observed.tsv")}
comp = tsv("competition.tsv")
stat = {(x["i"], x["sample"], x["truth"]): x for x in tsv("power.tsv")}
conf = tsv("conflict.tsv")


def span(a, b):
    return next(
        (i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b))
    )


def extend(c):
    cc, pp = files(dirs[c])
    seq = dict(seqs(cc + pp))
    paths = []
    for i, (s, a, b, _, sig) in model(c).items():
        k = index[i]
        r = by[k][0]
        ch = seq[r["child"]]
        lo, hi, delta = [int(r[z]) for z in ("low", "high", "delta")]
        for p in PARENTS:
            for ctg, pos, strand in loc[i, p, "R", 20000, c]:
                bg = seq[ctg]
                start = pos
                if strand == "-":
                    start = len(bg) - pos - len(b)
                    bg = rc(bg)
                assert bg[start : start + len(b)] == b
                l = start + PAD
                h = start + len(b) - PAD
                x, y = ch[:lo][::-1], bg[:l][::-1]
                u, v = ch[hi + max(0, delta) :], bg[h:]
                left = span(x, y)
                right = span(u, v)
                paths.append(
                    dict(
                        i=i,
                        person=p,
                        ctg=ctg,
                        pos=pos,
                        strand=strand,
                        left=left,
                        right=right,
                        ends_left=int(left == min(len(x), len(y))),
                        ends_right=int(right == min(len(u), len(v))),
                    )
                )
    return paths


with get_context("fork").Pool(workers(7)) as pool:
    flanks = [x for block in pool.map(extend, chroms) for x in block]
write("flanks.tsv", flanks)
out = []
controls = []
detail = []


def bysample(i, s, role):
    return [q for q in comp if q["i"] == i and q["sample"] == s and q["role"] == role]


def tied(qs):
    return sum(q["state"] in ("SINGLE", "MULTI") for q in qs)


def peers(i, s, t):
    return sorted(h for h in kids - {s} if loc[i, h, t, 20000, "check"])


def joined(xs):
    return ",".join(map(str, xs)) or "."


for c in chroms:
    for i, (s, a, b, _, sig) in model(c).items():
        k = index[i]
        r = by[k][0]
        child = int(obs[i, s]["alt"])
        ch = sum(q["state"] == "SINGLE" for q in bysample(i, s, "ALT"))
        sib = peers(i, s, "A")
        sibref = peers(i, s, "R")
        ca = bool(loc[i, s, "A", 20000, "check"])
        altbg = [p for p in PARENTS if loc[i, p, "A", 20000, c]]
        refbg = [p for p in PARENTS if loc[i, p, "R", 20000, c]]
        palt = sum(int(obs[i, p]["alt"]) for p in PARENTS)
        if k not in rank:
            carriers = sum(int(obs[i, p]["alt"]) for p in altbg)
            # Collapse exact matches of the child path in either orientation across all controls.
            sig0 = hashlib.sha256(min(a, rc(a)).encode()).hexdigest()[:24]
            controls.append(
                dict(
                    i=i,
                    chrom=c,
                    child=s,
                    delta=r["delta"],
                    seq=sig0,
                    parent=joined(altbg),
                    sib_alt=joined(sib),
                    child_alt=child,
                    carrier_alt=carriers,
                    parent_alt=palt,
                    informative=int(bool(altbg) and child >= 3),
                    shared_control=int(bool(altbg) and child >= 3 and bool(sib)),
                    miss=int(palt == 0),
                )
            )
            continue
        assert child == int(rank[k]["child_alt"]) and palt == int(rank[k]["parent_alt"])
        src = refbg[0] if len(refbg) == 1 else "."
        for p in PARENTS:
            rr = bysample(i, p, "REF")
            ref = tied(rr)
            det = sum(q["replay"] == "DETECTED" for q in rr)
            assert sum(q["replay"] != "." for q in rr) == ref
            z = stat.get((i, p, "ALT"))
            rate = int(z["ALT"]) / int(z["n"]) if z else None
            paths = [e for e in flanks if e["i"] == i and e["person"] == p]
            best = [
                v
                for v in paths
                if all(
                    v == w or (v["left"] > w["left"] and v["right"] > w["right"])
                    for w in paths
                )
            ]
            detail.append(
                dict(
                    i=i,
                    person=p,
                    raw_ref=len(rr),
                    competitive_ref=ref,
                    observed_alt=obs[i, p]["alt"],
                    replay_n=ref,
                    replay_detected=det,
                    conditional_alt=rate if z else ".",
                    min_alt_for_95=math.ceil(math.log(0.05) / math.log(1 - rate))
                    if rate and rate < 1
                    else ".",
                    exact_ref=len(paths),
                    best=best[0]["ctg"] if len(best) == 1 else ".",
                    exact_alt=len(loc[i, p, "A", 20000, c]),
                )
            )
        d = next((z for z in detail[-2:] if z["person"] == src), None)
        prev = [x for x in conf if x["i"] == i]
        alt_other = sum(int(v["better_other"]) for v in prev)
        weak = sum(
            int(v["better_other"]) == 0 and int(v["target_ed"]) > 0.01 * int(v["bp"])
            for v in prev
        )
        status = "RETAIN"
        if palt or altbg or sib:
            status = "CHECK_SHARED_ALT"
        elif ch >= 3 and ca and d and d["competitive_ref"] >= 3 and d["best"] != ".":
            if int(rank[k]["prior_parent_alt"]) > 0:
                status = "CONFLICT_REVIEW"
            elif d["replay_detected"] >= 3:
                status = "FAMILY_SUPPORTED" if sibref else "STRUCTURE_SUPPORTED"
        out.append(
            dict(
                i=i,
                group=k,
                sample=s,
                chrom=c,
                delta=r["delta"],
                previous=rank[k]["tier"],
                tier=status,
                child_alt=child,
                child_single=ch,
                child_assembly=int(ca),
                sib_ref=joined(sibref),
                sib_alt=joined(sib),
                source=src,
                source_ref=d["competitive_ref"] if d else ".",
                source_paths=d["exact_ref"] if d else ".",
                best_bg=d["best"] if d else ".",
                replay=d["replay_detected"] if d else ".",
                sim_alt=d["conditional_alt"] if d else ".",
                other_ref=sum(
                    z["competitive_ref"] for z in detail[-2:] if z["person"] != src
                )
                if d
                else ".",
                prior_conflicts=len(prev),
                rival=alt_other,
                unplaced=weak,
                call="UNRESOLVED",
            )
        )
assert len(out) == len(rank) and len(controls) + len(out) == len(index)
write("final.tsv", [dict(q, evidence=q["tier"]) for q in out])
write("calls.tsv", out)
write("parents.tsv", detail)
write("controls.tsv", controls)
stats = {}
for key in ["informative", "shared_control"]:
    a = [z for z in controls if z[key]]
    stats[key] = dict(
        groups=len(a),
        unique_sequences=len({z["seq"] for z in a}),
        any_miss=sum(z["miss"] for z in a),
        carrier_miss=sum(not z["carrier_alt"] for z in a),
        carrier_lt3=sum(z["carrier_alt"] < 3 for z in a),
        unique_lt3=len({z["seq"] for z in a if z["carrier_alt"] < 3}),
    )
stats["tiers"] = dict(Counter(q["tier"] for q in out))
stats["calls_sha"] = sha("calls.tsv")
Path("summary.json").write_text(json.dumps(stats, indent=2))
print(stats)
