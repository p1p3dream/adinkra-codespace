#!/usr/bin/env python3
import hashlib
import json
import os
import re
import signal
import sys
import time
from pathlib import Path

from check_primal_cubic_stream_replay import load_shard

group = 5
old = int(Path("physical-production.pid").read_text())
binary = Path.home() / "adynkra-runs/physical-pbw-cache.5KVeDL/target/release/adinkra-codespace"
sha = "2ec25671751b7ddd42d6b1cb312bfe0880d964503b9a2beed8915b088ea1bb64"
if hashlib.sha256(binary.read_bytes()).hexdigest() != sha:
    sys.exit("Handoff cancelled: cached binary changed.")
if "whole group 3 matched the original source transcript and both row arrays" not in (binary.parents[2] / "cached-full.log").read_text():
    sys.exit("Handoff cancelled: full replay missing.")
proc = Path(f"/proc/{old}")
start = (proc / "stat").read_text().split()[21]

def live_original():
    try:
        args = (proc / "cmdline").read_bytes()
        return ((proc / "stat").read_text().split()[21] == start
                and b"adynkra-11d-second-momentum-p3-gpu-physical-x5-stream\x003-43\x00" in args)
    except OSError:
        return False

print(f"Waiting for original worker {old} to publish both complete group-5 blocks.", flush=True)
paths = {name: Path(f"production/{name}/{name}-g05-w00000-00140.json") for name in ("leading", "cubic")}
while not all(p.is_file() for p in paths.values()):
    if not live_original():
        sys.exit("Handoff cancelled: original worker is not live.")
    time.sleep(0.25)
reports = {name: load_shard(p, name, physical_x5=True)[0] for name, p in paths.items()}
a,b = reports["leading"],reports["cubic"]
for k in ("group","ordinals","source_sha256_by_lane","raw_terms_by_lane","word_count_total","physical_x5_readout_sha256"):
    assert a[k] == b[k], k
assert a["group"] == group and a["ordinals"] == [5,6] and a["word_count_total"] == 140
with Path("physical-production.log").open("rb") as f:
    f.seek(max(0, f.seek(0, 2) - 30_000))
    tail = f.read().decode(errors="replace")
if any(int(n) >= 1 for n in re.findall(r'"group":6[^\n]*"word":(\d+)', tail)):
    sys.exit("Original worker already made meaningful group-6 progress. Left running.")
if not live_original():
    sys.exit("Handoff cancelled: original worker identity changed.")
print(f"Both group-5 blocks authenticated; replacing worker {old} after its durable boundary.", flush=True)
os.kill(old, signal.SIGTERM)
for _ in range(100):
    if not live_original():
        break
    time.sleep(0.05)
else:
    sys.exit("Original worker did not stop. Not launching another.")
env = {**os.environ, "LC_ALL": "C", "ADYNKRA_GPU_CACHE_PREPARED_PBW": "1"}
maps = Path.home() / "adynkra-runs/second-momentum-full-maps-composite-20260824"
os.execve(binary, [
    str(binary), "adynkra-11d-second-momentum-p3-gpu-physical-x5-stream",
    "6-43", str(maps), "production-cached", "all", "0", "10737418240",
], env)
