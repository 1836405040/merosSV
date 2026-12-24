from paths17 import *


def capped(n):
    return n / (n + 3.0)


def rankset(data, mode):
    paths = defaultdict(list)
    for r in data:
        a = r["alt_mass"] if mode != "unique" else int(r["child_single"])
        b = r["replay_mass"]
        shared = r["band"].startswith("F") or int(r["parent_alt20"]) > 0
        strong = r["full_child"] == "1" and r["full_ref"] == "1"
        if shared:
            tier = "F_shared_risk"
        elif r["child_assembly"] == "0":
            tier = "E_not_reproduced"
        elif a >= 3 and b > 0 and strong:
            tier = "A_pair"
        elif a >= 3:
            tier = "B_child"
        elif strong and r["sib_ref"] != ".":
            tier = "C_family"
        else:
            tier = "D_other"
        # Saturate molecular support rather than rewarding depth indefinitely.
        # Parent is a supporting component: simulation is conditional, never a genotype.
        signal = capped(a)
        sim = (int(r["sim_alt"]) / int(r["sim_n"])) if r["sim_n"] != "." else 0.0
        parent = capped(b) * math.sqrt(sim)
        context = int(r["full_min"])
        quality = signal * (1 + parent)
        key = (
            tier,
            -quality,
            -context,
            -int(r["balanced_flank_bp"]),
            r["conflict_review"] == "1",
        )
        paths[r["group"]].append(
            (key, dict(r, tier=tier, review_score=round(quality, 6)))
        )
    assert paths
    units = defaultdict(list)
    for g, ls in paths.items():
        k, r = max(ls, key=lambda v: v[0])
        u = r["eq"] if len(ls) == 1 and mode != "unmerged" else "group" + r["i"]
        units[u].append((k, r))
    records = []
    for u, ls in units.items():
        # Same child and REF background in the full assemblies. Use conservative rank, do not pool counts.
        k, r = max(ls, key=lambda v: v[0])
        records.append(
            (
                k,
                dict(
                    r,
                    unit=u,
                    groups=len(ls),
                    members=",".join(sorted(z["i"] for _, z in ls)),
                ),
            )
        )
    out = []
    for key, items in itertools.groupby(
        sorted(records, key=lambda v: v[0]), key=lambda v: v[0]
    ):
        block = list(items)
        start = len(out) + 1
        end = len(out) + len(block)
        out.extend(dict(rank_first=start, rank_last=end, **r) for _, r in block)
    assert sum(x["groups"] for x in out) == len(paths)
    return out


def main():
    cx = {r["i"]: r for r in rows("context.tsv")}
    cand = rows(U / "path_scores.tsv")
    lookup = {r["i"]: r for r in cand}
    assert set(cx) == set(lookup)
    ac = defaultdict(set)
    rcount = defaultdict(set)
    replay = defaultdict(set)
    for r in rows(U / "molecules.tsv"):
        i = r["i"]
        if i not in cx or r["state"] not in ("SINGLE", "MULTI"):
            continue
        s = r["sample"]
        mid = r["zmw_hash"]
        if s == lookup[i]["sample"] and r["allele"] == "ALT":
            ac[i].add(mid)
        if s == lookup[i]["source"] and r["allele"] == "REF":
            rcount[i].add(mid)
            if int(r["replay"]):
                replay[i].add(mid)
    data = []
    for x in cand:
        i = x["i"]
        z = cx[i]
        n = int(z["local_a"])
        m = int(z["local_r"])
        assert len(ac[i]) == int(x["child_single"]) + int(x["child_multi"])
        assert len(rcount[i]) == int(x["source_ref"]) and len(replay[i]) == int(
            x["replay"]
        )
        assert n and (m or not rcount[i])
        data.append(
            dict(
                x,
                **{k: v for k, v in z.items() if k != "i"},
                alt_mass=len(ac[i]) / n,
                ref_mass=len(rcount[i]) / max(m, 1),
                replay_mass=len(replay[i]) / max(m, 1),
            )
        )
    write("path_evidence.tsv", data)
    write("primary.tsv", rankset(data, "primary"))


if __name__ == "__main__":
    main()
