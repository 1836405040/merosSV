"""Search both parental haplotypes with the same queries used for children."""

from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess
from settings import PP, full, workers

program = Path(__file__).with_name("find")
query = Path("../native12_v15/native12_v12/combined.query")
jobs = [(str(full(s, h)), f"{s}.hap{h}") for s in PP for h in (1, 2)]


def search(job):
    fasta, name = job
    with open(name + ".tsv", "w") as out:
        subprocess.run([program, query, fasta], stdout=out, check=True)


if __name__ == "__main__":
    with ThreadPoolExecutor(workers(4)) as pool:
        list(pool.map(search, jobs))
    Path("parent.json").write_text(json.dumps(dict(files=jobs), indent=2))
