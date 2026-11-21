#!/usr/bin/env python3
"""Exact filtered h14 split-source jets on the h12-coordinate kernel."""

import hashlib
import json
import struct
from fractions import Fraction
from pathlib import Path

import numpy as np

from p06_grade10_full38_post_h4_intersection import nullspace, rank
from p06_grade10_h12_full21_row0_2_dual_independent_v1 import formal_source, transform


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = BASE / "actual-image-curvature-fourform-grade10-full38-source-manifest.json"
INVENTORY = BASE / "actual-image-curvature-fourform-grade10-h12-h26-cumulative-coordinate-image-preflight-v1.json"
H12 = BASE / "actual-image-curvature-fourform-grade10-h12-formal-source-cache-v1.json"
BINDER = BASE / "actual-image-curvature-fourform-grade10-h12-row0-2-necessary-binder-v1.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
OUT = BASE / "actual-image-curvature-fourform-grade10-h14-actual-source-jets-on-h12-kernel-v1.json"
ACTIVE = ((0, 12), (4, 10), (5, 10), (6, 10), (7, 10), (8, 10), (9, 10),
          (19, 8), (20, 8), (21, 8), (22, 8), (23, 8), (24, 8),
          (31, 6), (32, 6), (33, 6), (36, 4))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def payload_hash(records):
    digest = hashlib.sha256()
    for mask, value in sorted(records.items()):
        digest.update(struct.pack("<Iq", mask, value))
    return digest.hexdigest()


def main():
    assert not OUT.exists()
    manifest, inventory, h12, binder = [json.loads(p.read_text()) for p in
                                       (MANIFEST, INVENTORY, H12, BINDER)]
    assert all(x["passed"] for x in (manifest, inventory, h12, binder))
    columns = manifest["ordered_columns"]
    assert len(columns) == 38
    gamma_blob = GAMMA.read_bytes()
    assert gamma_blob[:8] == b"SQPGATE1"
    gamma = np.frombuffer(gamma_blob, dtype="<i2", count=11 * 32 * 32, offset=72).astype(np.int64).reshape(11, 32, 32)
    h = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    local = [(int(h[i, i]), int(h[16 + i, i]),
              int(h[i, 16 + i]), int(h[16 + i, 16 + i])) for i in range(16)]
    jets = {}
    supports = []
    for index, n in ACTIVE:
        formal = formal_source(columns[index])
        split = transform(formal, local, n)
        assert all(value % 2 == 0 for value in split.values())
        split = {mask: value // 2 for mask, value in split.items() if value}
        jets[index] = split
        supports.append({"source_index": index, "radical_degree": n,
                         "formal_support": len(formal), "filtered_split_support": len(split),
                         "split_sha256": payload_hash(split),
                         "first_cell": list(min(split.items())) if split else None})
        print(index, n, len(formal), len(split), flush=True)
    assert not jets[0] and not jets[8] and not jets[9] and not jets[24]
    assert all(jets[i] for i in (4, 5, 6, 7))
    h12_indices = [item["index"] for item in h12["entries"]]
    branches = {}
    for sign in ("plus", "minus"):
        source_basis = [[Fraction(x) for x in v]
                        for v in binder["branches"][sign]["remaining_source_basis"]]
        h12_coordinate = [[v[i] for v in source_basis] for i in h12_indices]
        kernel = nullspace(h12_coordinate, 14)
        assert len(kernel) == 5
        source_lines = [[sum(kernel[k][j] * source_basis[j][i] for j in range(14))
                         for i in range(38)] for k in range(5)]
        selected = []
        witness = []
        seen = set()
        for index, n in ACTIVE:
            for mask in sorted(jets[index]):
                if (n, mask) in seen:
                    continue
                seen.add((n, mask))
                # All sources with a different radial count are disjoint sectors.
                row = [sum(line[i] * jet.get(mask, 0)
                           for i, jet in ((i, jets[i]) for i, ni in ACTIVE if ni == n))
                       for line in source_lines]
                if rank(selected + [row], 5) > len(selected):
                    selected.append(row)
                    witness.append({"radical_degree": n, "mask": mask,
                                    "row": [str(x) for x in row]})
                if len(selected) == 5:
                    break
            if len(selected) == 5:
                break
        branches[sign] = {"h12_coordinate_kernel_dimension": 5,
                          "h14_actual_split_jet_rank_on_h12_kernel": rank(selected, 5),
                          "h14_split_witness_rows": witness}
        print(sign, rank(selected, 5), witness, flush=True)
    report = {"schema": "p06-grade10-h14-actual-source-jets-on-h12-kernel-v1",
              "passed": True, "active_h14_sources": supports, "branches": branches,
              "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in
                               (MANIFEST, INVENTORY, H12, BINDER, GAMMA)},
              "scope": "Exact source-only filtered h14 jet on the selected h12-coordinate kernel. All 17 formal candidate blocks are transported by the disjoint local-pair exterior rotor and common A-prime /2. Split-cell witness rows test rank on the h12-coordinate kernel in both branches. Full Fhat target, h13 ambient correction quotient, and selector exclusion remain open."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
