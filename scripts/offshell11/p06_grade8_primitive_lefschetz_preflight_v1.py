#!/usr/bin/env python3
"""Bounded wedge-raised highest-seed availability for grade-eight primitives."""

import hashlib
import json
import struct
from pathlib import Path

from p06_grade18_hook_highest_seeds import coefficient
from p06_psi_gamma_traceless_highest import source_step

ROOT = Path(__file__).resolve().parents[2]
ARCHIVE = ROOT / "data/eleven_dimensional_spinor_bridge"
P06 = ROOT / "docs/11d-offshell-work/P06"
OUT = P06 / "actual-image-curvature-fourform-grade8-primitive-lefschetz-preflight-v1.json"

import sys
sys.path.insert(0, str(ROOT / "scripts"))
from generate_level18_direct_kernels import half_groups, highest, weight_basis


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank_mod(states, prime):
    pivots = []
    for mask in sorted(set().union(*(state.keys() for state in states))):
        row = [state.get(mask, 0) % prime for state in states]
        for pivot, old in pivots:
            if row[pivot]:
                factor = row[pivot]
                row = [(a - factor*b) % prime for a, b in zip(row, old)]
        pivot = next((i for i, value in enumerate(row) if value), None)
        if pivot is not None:
            inv = pow(row[pivot], -1, prime)
            pivots.append((pivot, [value*inv % prime for value in row]))
            if len(pivots) == len(states):
                return len(pivots)
    return len(pivots)


def main():
    assert not OUT.exists()
    groups = []
    bindings = {}
    for label, source_level, target_level, copies in (
            ("20010", 14, 16, 4),
            ("30100", 12, 16, 1),
            ("30010", 12, 18, 2)):
        source_basis = weight_basis(source_level, highest(label), half_groups(0), half_groups(16))
        target_basis = weight_basis(target_level, highest(label), half_groups(0), half_groups(16))
        states = []
        entries = []
        for copy in range(1, copies+1):
            candidates = list(ARCHIVE.glob(f"level{source_level}_{label}_highest_weight_kernel_{copy}.*"))
            if not candidates and copies == 1:
                candidates = list(ARCHIVE.glob(f"level{source_level}_{label}_highest_weight_kernel.*"))
            assert len(candidates) == 1
            path = candidates[0]
            blob = path.read_bytes()
            fmt = "i" if path.suffix == ".i32le" else "h"
            assert len(blob) == struct.calcsize("<"+fmt) * len(source_basis)
            values = struct.unpack("<"+fmt*len(source_basis), blob)
            seed = {mask: value for mask, value in zip(source_basis, values) if value}
            assert seed and all(not source_step(seed, root, True) for root in range(5))
            state = {mask: value for mask in target_basis
                     if (value := coefficient(mask, seed, (target_level-source_level)//2))}
            assert state and all(not source_step(state, root, True) for root in range(5))
            states.append(state)
            bindings[str(path.relative_to(ROOT))] = hashlib.sha256(blob).hexdigest()
            digest = hashlib.sha256()
            for mask, value in sorted(state.items()):
                digest.update(struct.pack("<Iq", mask, value))
            entries.append({"copy": copy, "archive": str(path.relative_to(ROOT)),
                            "archive_sha256": bindings[str(path.relative_to(ROOT))],
                            "source_highest_support": len(seed),
                            "target_highest_support": len(state),
                            "target_highest_max_abs": max(map(abs, state.values())),
                            "target_highest_record_sha256": digest.hexdigest()})
        ranks = {str(prime): rank_mod(states, prime) for prime in (1000000007, 2147483647)}
        assert all(rank == copies for rank in ranks.values())
        groups.append({"label": label, "source_level": source_level,
                       "target_level": target_level, "wedge_power": (target_level-source_level)//2,
                       "target_weight_basis_size": len(target_basis),
                       "independent_seed_count": copies,
                       "modular_rank": ranks, "entries": entries})
    report = {"schema": "p06-grade8-primitive-lefschetz-preflight-v1", "passed": True,
              "wedge_derived_highest_lines": 7, "direct_archived_highest_lines": 5,
              "fresh_highest_lines_still_needed": 6,
              "fresh_highest_types": [
                  {"theta": 10, "irrep": "00100", "copies": 1},
                  {"theta": 16, "irrep": "30100", "copies": 1},
                  {"theta": 18, "irrep": "30010", "copies": 1},
                  {"theta": 18, "irrep": "40100", "copies": 2},
                  {"theta": 20, "irrep": "40010", "copies": 1}],
              "groups": groups, "input_sha256": bindings,
              "scope": "Exact wedge-raised highest-state existence and independent rank only. No D5 longitudinal descent, physical field pairing, cyclic export, complete primitive source, i64/VRAM cap, or C/Fhat selector claim."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+"\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
