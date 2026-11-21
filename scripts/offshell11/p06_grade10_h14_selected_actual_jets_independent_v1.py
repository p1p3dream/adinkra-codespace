#!/usr/bin/env python3
"""Independent bounded pair-factorized actual h14 split-jet canaries."""

import hashlib
import json
from pathlib import Path

import numpy as np

from p06_grade10_h12_full21_row0_2_dual_independent_v1 import formal_source
from p06_grade10_h12_a_line_later_jets_independent_v1 import transform

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = BASE / "actual-image-curvature-fourform-grade10-full38-source-manifest.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
OUT = BASE / "actual-image-curvature-fourform-grade10-h14-selected-actual-jets-independent-v1.json"
INDICES = (0, 4, 8, 9, 24)


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def radial_degree(item):
    degree = item["formal_degree"]
    for n in range(17):
        if n > degree or degree-n > 16:
            continue
        twice = item["q"] - 1 + n - degree//2
        if twice & 1 or twice//2 < item["s_power"]:
            continue
        if n + twice == 14:
            return n
    raise AssertionError(item["name"])


def main():
    assert not OUT.exists()
    manifest = json.loads(MANIFEST.read_text())
    assert manifest["passed"]
    blob = GAMMA.read_bytes()
    assert blob[:8] == b"SQPGATE1"
    gamma = np.frombuffer(blob, dtype="<i2", count=11*32*32, offset=72).astype(np.int64).reshape(11,32,32)
    inverse = np.eye(32, dtype=np.int64) - gamma[0] @ (gamma[1] + gamma[6])
    local = [(int(inverse[i,i]), int(inverse[i,16+i]),
              int(inverse[16+i,i]), int(inverse[16+i,16+i])) for i in range(16)]
    assert all(a*d-b*c == 2 for a,b,c,d in local)
    entries = []
    for index in INDICES:
        item = manifest["ordered_columns"][index]
        n = radial_degree(item)
        formal = formal_source(item)
        groups, counts, first = transform(formal, local, (n,))
        entries.append({"source_index": index, "name": item["name"],
                        "formal_degree": item["formal_degree"], "radical_degree": n,
                        "formal_support": len(formal), "pair_groups": groups,
                        "filtered_split_support": counts[n],
                        "first_nonzero_split_cell": list(first[n]) if first[n] else None,
                        "cyclic_payload_sha256": item["payload_sha256"]})
        print(index, n, counts[n], flush=True)
    assert entries[0]["filtered_split_support"] == 0
    assert entries[1]["filtered_split_support"] > 0
    assert all(e["filtered_split_support"] == 0 for e in entries[2:])
    report = {"schema": "p06-grade10-h14-selected-actual-jets-independent-v1",
              "passed": True, "entries": entries,
              "bindings": {str(p.relative_to(ROOT)): sha(p) for p in (MANIFEST,GAMMA)},
              "scope": "Independent common-parameter cyclic reconstruction, three D5 lowers, and pair-factorized inverse exterior rotor on five selected h14 channels. Demonstrates formal-coordinate activity need not imply an actual jet. Other twelve h14 blocks and any target/correction map remain open."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(OUT.relative_to(ROOT),sha(OUT))


if __name__=="__main__":main()
