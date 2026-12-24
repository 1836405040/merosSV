"""Family worker input and output helpers."""

import csv
import json

import pysam


def load(p):
    return json.loads(p.read_text())


def tab(p):
    with p.open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def dump(p, rows, fields=None):
    tmp = p.with_suffix(".tmp")
    with tmp.open("w") as f:
        w = csv.DictWriter(
            f, fields or list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        w.writeheader()
        w.writerows(rows)
    tmp.replace(p)


def rc(s):
    return s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def seqs(p):
    with pysam.FastxFile(str(p)) as f:
        for a in f:
            yield a.name, a.sequence.upper()


def cfg(root):
    return load(root / "config.json")


def regional(root, c, s):
    m = load(root / "native12_v15/panel" / c / "discovery_manifest.json")
    for row in m["parent_haplotypes"] + m["child_haplotypes"]:
        if row["sample"] == s:
            yield from seqs(row["fasta"])
