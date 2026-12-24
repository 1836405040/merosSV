"""Evidence-only triage. Never promotes a call based on parental non-observation."""

from short16 import *
import itertools


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def lower(k, n):
    if not n:
        return 0.0
    x = k / n
    z = 1.96
    return (
        x + z * z / (2 * n) - z * math.sqrt(x * (1 - x) / n + z * z / (4 * n * n))
    ) / (1 + z * z / n)


def main():
    a = defaultdict(Counter)
    sim = {}
    raw = []
    power = []
    for job in jobs:
        rows, stats = read(Path("competition") / (path(*job).name + ".pkl"))
        for r in stats:
            sim[r["i"], r["sample"]] = r
            power.append(r)
        for i, s, mid, v, state, rep, short, conflict in rows:
            z = a[i, s]
            z[v] += 1
            z[v + "_" + state] += 1
            z["replay"] += rep
            z["alt_amb"] += int(conflict)
            z["short_alt"] += int(short and v == "ALT")
            raw.append(
                dict(
                    i=i,
                    sample=s,
                    zmw_hash=mid,
                    allele=v,
                    state=state,
                    replay=rep,
                    short_support=short,
                    conflict_alt=int(conflict),
                )
            )
    assert len(raw) == len({(r["i"], r["sample"], r["zmw_hash"]) for r in raw})
    write("molecules.tsv", raw)
    if not raw:
        Path("molecules.tsv").write_text(
            "i\tsample\tzmw_hash\tallele\tstate\treplay\tshort_support\tconflict_alt\n"
        )
    write("simulation.tsv", power)
    controls = []

    def parent_signal(z):
        return z["ALT"] + z["alt_amb"]

    for r in ctrl:
        i = r["i"]
        parents = r["parent"].split(",") if r["parent"] != "." else []
        assert all(p in PARENTS for p in parents)
        carrier = sum(a[i, p]["ALT"] for p in parents)
        placed = sum(a[i, p]["ALT_SINGLE"] + a[i, p]["ALT_MULTI"] for p in parents)
        controls.append(
            dict(
                **r,
                child_core=a[i, r["child"]]["ALT"],
                new_carrier=carrier,
                new_placed=placed,
                new_any=sum(a[i, p]["ALT"] for p in PARENTS),
                opportunity=int(bool(parents)),
            )
        )
    write("controls.tsv", controls)
    # Compare fixed V15 positive controls including those no longer recruited. Collapse duplicate ALT sequences conservatively.
    report = []
    for name in ["shared_control", "informative", "opportunity"]:
        subset = [r for r in controls if int(r[name])]
        for field in [
            "parent_alt",
            "new_any",
            "carrier_alt",
            "new_carrier",
            "new_placed",
        ]:
            byseq = defaultdict(list)
            for x in subset:
                byseq[x["seq"]].append(int(x[field]))
            seq = [min(v) for v in byseq.values()]
            report.append(
                dict(
                    set=name,
                    measure=field,
                    groups=len(subset),
                    zero=sum(int(x[field]) == 0 for x in subset),
                    lt3=sum(int(x[field]) < 3 for x in subset),
                    unique_seq=len(seq),
                    seq_any_zero=sum(x == 0 for x in seq),
                    seq_any_lt3=sum(x < 3 for x in seq),
                )
            )
    write("calibration.tsv", report)
    fixed = [r for r in controls if r["shared_control"] == "1"]

    # Use a descriptive carrier-detection index by child core support. No estimation of population FDR.
    def stratum(n):
        return "0-2" if n < 3 else "3-7" if n < 8 else "8+"

    calibration = {}
    for label in ("0-2", "3-7", "8+"):
        subset = [r for r in fixed if stratum(r["child_core"]) == label]
        groups = defaultdict(list)
        for r in subset:
            groups[r["seq"]].append(r["new_placed"])
        hit = sum(min(v) > 0 for v in groups.values())
        calibration[label] = dict(
            stratum=label,
            ctrl_detected=hit,
            ctrl_n=len(groups),
            ctrl_index=round(lower(hit, len(groups)), 6),
        )
    write("strata.tsv", list(calibration.values()))
    order = defaultdict(list)
    for r in cand:
        i = r["i"]
        ch = a[i, r["sample"]]
        source = r["source"]
        p = a[i, source]
        pars = [a[i, x] for x in PARENTS]
        alt = ch["ALT_SINGLE"]
        ref = p["REF_SINGLE"] + p["REF_MULTI"]
        rep = p["replay"]
        z = sim.get((i, source), {})
        assert ref == z.get("ref_n", 0) and rep <= ref
        sim_lb = lower(z.get("sim_alt", 0), z.get("sim_n", 0))
        # Same molecule is counted only once. RIVAL is never treated as proof of parental absence.
        pa = sum(parent_signal(x) for x in pars)
        rival = sum(x["ALT_RIVAL"] for x in pars)
        risk = pa - rival
        shared = (
            r["sib_alt"] != "."
            or r["other_status"] == "SHARED_ALT_REVIEW"
            or int(r["parent_alt"]) > 0
        )
        verified = r["child_assembly"] == "1"
        resolved = source != "." and r["best_bg"] != "."
        sib = r["sib_ref"] != "."
        flags = bool(pa or int(r["legacy_parent_alt"]))
        ctl = calibration[stratum(ch["ALT"])]
        if shared or risk:
            band = "F_shared_or_unresolved_parent_signal"
        elif not verified:
            band = "E_no_child_assembly_replication"
        elif alt >= 3 and rep >= 3 and resolved:
            band = "A_paired_molecules"
        elif alt >= 3:
            band = "B_child_molecules"
        elif sib:
            band = "C_sibling_ref"
        else:
            band = "D_assembly"
        strength = min(alt, rep)
        key = (
            band,
            -strength,
            -alt,
            flags,
            not resolved,
            not sib,
            -min(sim_lb, ctl["ctrl_index"]),
            -int(r["balanced_flank_bp"]),
            -int(r["total_flank_bp"]),
        )
        g = r["group"].split("|ref=")[0]
        info = dict(
            group=g,
            i=i,
            sample=r["sample"],
            chrom=r["chrom"],
            delta=r["delta"],
            band=band,
            old_band=r["band"],
            old_single=r["child_single"],
            child_core=ch["ALT"],
            child_single=alt,
            child_multi=ch["ALT_MULTI"],
            child_rival=ch["ALT_RIVAL"],
            source=source,
            source_ref=ref,
            replay=rep,
            sim_alt=z.get("sim_alt", "."),
            sim_n=z.get("sim_n", "."),
            parent_alt_like=pa,
            parent_rival=rival,
            parent_unresolved=risk,
            previous_parent_alt=r["parent_alt"],
            legacy_parent_alt=r["legacy_parent_alt"],
            conflict_review=int(flags),
            sib_ref=r["sib_ref"],
            sib_alt=r["sib_alt"],
            other_status=r["other_status"],
            child_assembly=r["child_assembly"],
            best_bg=r["best_bg"],
            balanced_flank_bp=r["balanced_flank_bp"],
            **ctl,
            call="UNRESOLVED",
        )
        order[g].append((key, info))

    write("path_scores.tsv", [r for vals in order.values() for k, r in vals])


if __name__ == "__main__":
    main()
