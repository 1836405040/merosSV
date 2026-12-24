"""Configuration shared by the isolated Linux worker processes."""

import json
import os
from pathlib import Path

config = json.loads(Path(os.environ["MEROSSV_CONFIG"]).read_text())
PARENTS = PP = tuple(config["parents"])
KIDS = tuple(config["children"])


def workers(requested):
    return max(1, min(config["workers"], requested))


def full(sample, hap):
    return Path(config["assemblies"][sample][int(hap) - 1])


def seed_offset(sample):
    return 7 + PP.index(sample)
