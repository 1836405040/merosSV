from chain13 import *

maps = tsv("mapping.tsv")
paths = tsv("other_parent.tsv")
tr = []
extra = []
assert len(maps) == len(current) * 4
assert len(paths) == sum(int(v["valid"]) for v in maps if v["role"] == "other")
old = tsv(V12 / "competition.tsv")
new = tsv("molecules.tsv")
rows = []
for i, q in current.items():
    p = next(s for s in PARENTS if s != q["source"])
    candidates = [x for x in paths if x["i"] == i]
    own = [x for x in candidates if int(x["competitive"]) >= 3]
    ref = [x for x in own if x["context"] == "REF_LIKE"]
    matching = [
        x for x in tr if x["i"] == i and x["opposite"] == "1" and x["flank"] == "20000"
    ]
    ex = [x for x in extra if x["i"] == i]
    er = [x for x in ex if x["child_ed"] == "0"]
    same = {
        r["molecule"]
        for r in old
        if r["i"] == i and r["sample"] == p and r["role"] == "REF"
    }
    now = {r["molecule"] for r in new if r["i"] == i and r["status"] == "OWN"}
    tag = "NO_TWO_SIDED_MODEL"
    if candidates:
        tag = "PATH_UNSUPPORTED"
    if own:
        tag = "DIFFERENT_STRUCTURE"
    if ref:
        tag = "REF_MODEL_SUPPORTED"
    if any(r["context"] == "ALT_LIKE" for r in own):
        tag = "SHARED_ALT_REVIEW"
    rr = ref[0] if len(ref) == 1 else {}
    rows.append(
        dict(
            q,
            other_parent=p,
            other_paths=len(candidates),
            other_competitive_paths=len(own),
            other_status=tag,
            own_ref=rr.get("competitive", "."),
            own_replay=rr.get("replay", "."),
            own_amb=rr.get("amb", "."),
            sim_detected=rr.get("sim_alt", "."),
            sim_total=rr.get("sim_n", "."),
            previous_overlap=len(same & now),
            opposite_exact_20kb=".",
            approx_proposals=len(ex) if ex else ".",
            opposite_exact_8kb=len(er) if ex else ".",
            supported_haps=len(set(x["hap"] for x in own)),
        )
    )
write("final.tsv", rows)
assert len(rows) == len(current) and all(r["call"] == "UNRESOLVED" for r in rows)
st = dict(
    n=len(rows),
    counts=dict(Counter(q["other_status"] for q in rows)),
    path_classes=dict(Counter(r["context"] for r in paths)),
    tested_paths=len(paths),
    groups_with_path=len(set(r["i"] for r in paths)),
    source_ref_exact=len(
        {
            r["i"]
            for r in tsv("paths.tsv")
            if current[r["i"]]["source"] == r["person"] and r["ref_ed"] == "0"
        }
    ),
    inputs=sha(V12 / "final.tsv"),
    outputs=sha("final.tsv"),
    denovo_confirmed=0,
    cap=None,
)
Path("summary.json").write_text(json.dumps(st, indent=2))
print(st)
