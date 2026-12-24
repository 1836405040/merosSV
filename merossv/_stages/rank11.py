from screen11 import *

freeze = json.loads(Path("freeze.json").read_text())
for name in ("groups", "pairs"):
    assert sha(name + ".tsv") == freeze[name]
mm = tsv("molecules.tsv")
by = {(r["group"], r["person"]): r for r in mm}
groups = tsv("groups.tsv")
assert len(mm) == len(by) == len(groups) * 3
copies = Counter(
    (q["sample"], q["chrom"], by[q["group"], q["sample"]]["signature"]) for q in groups
)
out = []
for q in groups:
    g = q["group"]
    x, f, m = [by[g, s] for s in [q["sample"], PARENTS[0], PARENTS[1]]]
    assert x["signature"] == f["signature"] == m["signature"]
    copies_n = copies[q["sample"], q["chrom"], x["signature"]]
    alt = int(x["ALT"])
    pa = int(f["ALT"]) + int(m["ALT"])
    ref = max(int(v["REF"]) for v in [f, m] if v["person"] in q["parents"].split(","))
    old = int(q["prior_parent_alt"])
    if pa:
        state = "PARENT_ALT_SIGNAL"
    elif copies_n > 1:
        state = "COPY_AMBIGUOUS"
    elif old:
        state = "PROBE_CONFLICT"
    elif alt >= 3 and ref >= 3:
        state = "PRIORITY_REVIEW"
    elif int(q["prior_child_alt"]) >= 3 and int(q["prior_paired_ref"]) >= 3:
        state = "SHORT_PROBE_REVIEW"
    elif min(int(x["left"]), int(x["right"])) < 2:
        state = "FEW_MARKERS"
    elif alt < 3:
        state = "LOW_CHILD"
    else:
        state = "LOW_PAIRED_PARENT"
    z = dict(
        q,
        tier=state,
        copies=copies_n,
        markers_left=x["left"],
        markers_right=x["right"],
        child_alt=alt,
        child_ref=x["REF"],
        father_ref=f["REF"],
        mother_ref=m["REF"],
        father_alt=f["ALT"],
        mother_alt=m["ALT"],
        child_amb=x["AMB"],
        father_amb=f["AMB"],
        mother_amb=m["AMB"],
        paired_ref=ref,
        parent_alt=pa,
        signature=x["signature"],
    )
    out.append(z)
write("ranked.tsv", out)
Path("decision.json").write_text(
    json.dumps(
        dict(
            sha=sha("ranked.tsv"),
            molecules=sha("molecules.tsv"),
            counts=dict(Counter(z["tier"] for z in out)),
            script=sha(__file__),
            calls=0,
        ),
        indent=2,
    )
)
print(Counter(z["tier"] for z in out))
