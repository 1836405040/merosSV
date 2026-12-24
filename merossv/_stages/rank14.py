"""Run in a new results/native12_v14 directory. No truth input."""

from pathlib import Path
import csv, hashlib, json, itertools


def digest(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def read(p):
    with open(p, encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(p, rows):
    with open(p, "w", encoding="utf-8", newline="") as f:
        if not rows:
            return
        w = csv.DictWriter(
            f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        w.writeheader()
        w.writerows(rows)


def freeze():
    files = [
        "../native12_v13/final.tsv",
        "../native12_v12/flanks.tsv",
        "../native12_v11/ranked.tsv",
    ]
    rows, flanks, older = map(read, files)
    old = {r["group"]: r for r in older}
    assert len(rows) == len(old) == len(set(r["i"] for r in rows)) > 0
    assert set(old) == set(r["group"] for r in rows)
    data = []
    for r in rows:
        o = old[r["group"]]
        paths = [p for p in flanks if p["i"] == r["i"] and p["person"] == r["source"]]
        if r["source"] == ".":
            paths = [p for p in flanks if p["i"] == r["i"]]
            assert len(set(p["person"] for p in paths)) == 2 and r["best_bg"] == "."
            r["source_ref"] = "0"
        else:
            assert len(paths) == int(r["source_paths"])
        left, right = max(
            ((int(p["left"]), int(p["right"])) for p in paths),
            key=lambda t: (min(t), sum(t)),
        )
        resolved = r["best_bg"] != "."
        shared = (
            r["tier"] == "CHECK_SHARED_ALT" or r["other_status"] == "SHARED_ALT_REVIEW"
        )
        replicated = r["child_assembly"] == "1"
        sibling = r["sib_ref"] != "."
        if shared:
            band = "F_shared_signal"
        elif not replicated:
            band = "E_no_replication"
        elif r["tier"] in ("FAMILY_SUPPORTED", "STRUCTURE_SUPPORTED"):
            band = "A_molecular"
        elif r["tier"] == "CONFLICT_REVIEW":
            band = "B_conflict"
        elif sibling:
            band = "C_sibling_ref"
        else:
            band = "D_assembly"
        # Order only within bands. Unknown background is not negative parent evidence.
        key = (
            band,
            not resolved,
            not sibling,
            -min(left, right),
            -(left + right),
            -int(r["child_single"]),
            -int(r["source_ref"]),
        )
        info = {
            k: r[k]
            for k in "i group sample chrom delta tier child_assembly child_single child_alt sib_ref sib_alt source source_ref source_paths best_bg replay sim_alt other_status call".split()
        }
        if info["source"] == ".":
            info["source_ref"] = "."
        data.append(
            (
                key,
                dict(
                    band=band,
                    **info,
                    parent_alt=o["parent_alt"],
                    legacy_parent_alt=o["prior_parent_alt"],
                    balanced_flank_bp=min(left, right),
                    total_flank_bp=left + right,
                ),
            )
        )
    write("path_scores.tsv", [r for key, r in data])


if __name__ == "__main__":
    freeze()
