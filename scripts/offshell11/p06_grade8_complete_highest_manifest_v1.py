#!/usr/bin/env python3
"""Exact 18-channel grade-eight highest source inventory and basis checks."""

import hashlib
import json
import math
import struct
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from generate_level18_direct_kernels import half_groups, highest, weight_basis
from p06_psi_gamma_traceless_highest import source_step

P06 = ROOT / "docs/11d-offshell-work/P06"
ARCHIVE = ROOT / "data/eleven_dimensional_spinor_bridge"
OUT = P06 / "actual-image-curvature-fourform-grade8-complete18-highest-manifest-v1.json"
PRE = P06 / "actual-image-curvature-fourform-grade8-primitive-lefschetz-preflight-v1.json"
WEDGE = P06 / "actual-image-curvature-fourform-grade8-lefschetz-highest-export-v1.json"
CONTRACT = P06 / "actual-image-curvature-fourform-grade8-theta10-00100-highest-contraction-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def parse_sparse(path):
    blob = path.read_bytes()
    assert blob[:8] == b"P06G08H1"
    n = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12+12*n
    state = dict(struct.unpack_from("<Iq", blob, 12+12*i) for i in range(n))
    assert len(state) == n
    return state


def rank_mod(states, prime):
    pivots = {}
    for mask in sorted(set().union(*(s.keys() for s in states))):
        row = [s.get(mask, 0) % prime for s in states]
        while True:
            pivot = next((i for i, x in enumerate(row) if x), None)
            if pivot is None:
                break
            old = pivots.get(pivot)
            if old is None:
                inverse = pow(row[pivot], -1, prime)
                pivots[pivot] = [x*inverse % prime for x in row]
                break
            factor = row[pivot]
            row = [(x-factor*y) % prime for x, y in zip(row, old)]
        if len(pivots) == len(states):
            break
    return len(pivots)


def main():
    assert not OUT.exists()
    wedge = json.loads(WEDGE.read_text())
    contract = json.loads(CONTRACT.read_text())
    assert wedge["passed"] and contract["passed"]
    fresh = {(theta, label): json.loads((P06 / f"actual-image-curvature-fourform-grade8-"
                                                 f"theta{theta}-{label}-fresh-highest-kernel-v1.json").read_text())
             for theta, label in ((16, "30100"), (18, "30010"),
                                  (18, "40100"), (20, "40010"))}
    assert all(x["passed"] for x in fresh.values())
    source_paths = {}
    for item in wedge["records"]:
        source_paths[(item["theta"], item["irrep"], item["copy"])] = (ROOT / item["payload"], "wedge")
    source_paths[(10, "00100", 1)] = (ROOT / contract["highest_payload"], "contraction")
    # Two exact direct-kernel vectors are redundant with wedge vectors.  The
    # selected complements are established below by complete modular rank.
    complements = {(16, "30100"): 1, (18, "30010"): 3}
    for (theta, label), source in fresh.items():
        copies = [complements[(theta, label)]] if (theta, label) in complements else list(range(1, len(source["entries"])+1))
        initial = 2 if (theta, label) == (16, "30100") else 3 if (theta, label) == (18, "30010") else 1
        for i, old_copy in enumerate(copies, initial):
            payload = ROOT / source["entries"][old_copy-1]["payload"]
            source_paths[(theta, label, i)] = (payload, "fresh_kernel")
    direct = [(12, "00010", 1), (14, "10010", 1)] + [(14, "20100", i) for i in range(1,4)]
    bindings = {str(p.relative_to(ROOT)): sha(p) for p in (PRE, WEDGE, CONTRACT)}
    for (theta, label), source in fresh.items():
        path = P06 / f"actual-image-curvature-fourform-grade8-theta{theta}-{label}-fresh-highest-kernel-v1.json"
        bindings[str(path.relative_to(ROOT))] = sha(path)
    for theta, label, copy in direct:
        suffix = "" if copy == 1 and label != "20100" else f"_{copy}"
        candidate = list(ARCHIVE.glob(f"level{theta}_{label}_highest_weight_kernel{suffix}.*"))
        assert len(candidate) == 1
        path = candidate[0]
        basis = weight_basis(theta, highest(label), half_groups(0), half_groups(16))
        fmt = "i" if path.suffix == ".i32le" else "h"
        blob = path.read_bytes()
        assert len(blob) == struct.calcsize("<"+fmt)*len(basis)
        state = {mask: value for mask, value in zip(basis,
                 struct.unpack("<"+fmt*len(basis), blob)) if value}
        assert state and all(not source_step(state, r, True) for r in range(5))
        gcd = math.gcd(*state.values())
        state = {mask: value//gcd for mask, value in state.items()}
        output = P06 / (f"actual-image-curvature-fourform-grade8-theta{theta}-"
                        f"{label}-copy{copy}-highest-archive-v1.bin")
        assert not output.exists()
        output.write_bytes(b"P06G08H1"+struct.pack("<I", len(state))+
                           b"".join(struct.pack("<Iq", mask, value)
                                    for mask, value in sorted(state.items())))
        bindings[str(path.relative_to(ROOT))] = sha(path)
        source_paths[(theta, label, copy)] = (output, "archive")
    assert len(source_paths) == 18
    groups = {}
    entries = []
    for (theta, label, copy), (path, provenance) in sorted(source_paths.items()):
        state = parse_sparse(path)
        assert state and all(mask.bit_count() == theta for mask in state)
        assert all(not source_step(state, r, True) for r in range(5))
        groups.setdefault((theta, label), []).append(state)
        entries.append({"theta": theta, "irrep": label, "copy": copy,
                        "provenance": provenance, "highest_payload": str(path.relative_to(ROOT)),
                        "highest_payload_sha256": sha(path),
                        "highest_support": len(state), "highest_bytes": path.stat().st_size})
        bindings[str(path.relative_to(ROOT))] = sha(path)
    group_ranks = []
    for (theta, label), states in sorted(groups.items()):
        ranks = {str(prime): rank_mod(states, prime) for prime in (1000000007, 2147483647)}
        assert all(rank == len(states) for rank in ranks.values())
        group_ranks.append({"theta": theta, "irrep": label, "copies": len(states),
                            "modular_ranks": ranks})
    report = {"schema": "p06-grade8-complete18-highest-manifest-v1", "passed": True,
              "complete_primitive_highest_count": 18,
              "entries": entries, "group_ranks": group_ranks,
              "total_highest_payload_bytes": sum(e["highest_bytes"] for e in entries),
              "input_sha256": bindings,
              "scope": "Exact 18-dimensional primitive grade-eight highest-source basis, all-five raising residuals and two-prime copy independence. D5 longitudinal descent, field pairing, cyclic payload, generic nonnull C/Fhat and selector remain open."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+"\n")
    print(sha(OUT), report["total_highest_payload_bytes"])


if __name__ == "__main__":
    main()
