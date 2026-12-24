from bridge18 import *

assert Path("bridge.ok").exists()
counts = Counter()
for chrom, sample in json.loads(Path("jobs.json").read_text()):
    f = Path("parts") / f"{chrom}.{sample}.tsv"
    if f.stem.split(".")[1] not in PP:
        continue
    for line in f.open():
        i, s, m, h = line.split()
        if h != "2":
            counts[i] += 1
write("segments.tsv", [dict(i=i, parent_flags=counts[i]) for i in meta])
