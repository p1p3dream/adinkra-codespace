#!/usr/bin/env python3
"""Independent off-charge Fhat canary on the certified grade-ten source kernel."""
from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import struct

import numpy as np


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
CUDA = ROOT / "cuda/p06_curvature_fourform_longitudinal_membership_grade10_v1.cu"
PBW = ROOT / "results/primitive_scalar_pbw_v2/device.json.bin"
MANIFEST = P06 / "actual-image-curvature-fourform-grade10-full38-gpu-run-manifest-v2.json"
BINDER = P06 / "actual-image-curvature-fourform-grade10-selected11-all-image-factors-final-binder-v1.json"
SELECTED11 = P06 / "actual-image-curvature-fourform-grade10-h14-two-row-necessary-binder-v1.json"
NOTE = P06 / "actual-image-curvature-fourform-grade10-complete-ambient-nonnull-image-exclusion-20261101.md"
OUT = P06 / "actual-image-curvature-fourform-grade10-full-charge-fhat-scope-independent-v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


REVERSE16 = [int(f"{i:016b}"[::-1], 2) for i in range(65536)]


def reverse32(mask: int) -> int:
    return (REVERSE16[mask & 65535] << 16) | REVERSE16[mask >> 16]


def metric(i: int) -> int:
    return 1 if ((i & 21).bit_count() + i.bit_count()) & 1 else -1


def source_on_vacuum(entry: dict) -> dict[int, int]:
    path = ROOT / entry["payload"]
    raw = path.read_bytes()
    assert sha(path) == entry["payload_sha256"]
    assert raw[:8] == b"P06PSGH1"
    count, = struct.unpack_from("<I", raw, 8)
    assert len(raw) == 12 + 12 * count
    output: dict[int, int] = defaultdict(int)
    grade = entry["formal_degree"]
    for i in range(count):
        mask, value = struct.unpack_from("<Iq", raw, 12 + 12 * i)
        assert mask.bit_count() == grade and value
        sign = -1 if ((grade * (grade - 1) // 2) & 1) else 1
        remaining = mask
        while remaining:
            bit = remaining & -remaining
            index = bit.bit_length() - 1
            sign *= metric(index if index < 16 else 31 - index)
            remaining -= bit
        mapped = reverse32(mask)
        a = mapped & 65535
        b = reverse32(mapped) & 65535
        annihilator = a & ~b
        if annihilator:
            continue
        creator = b & ~a
        both = a & b
        scale = 1
        inversions = 0
        for j in range(16):
            if both >> j & 1:
                scale *= metric(j)
            if b >> j & 1:
                inversions += (a >> (j + 1)).bit_count() + (b >> (j + 1)).bit_count()
        if inversions & 1:
            scale = -scale
        output[creator] += value * sign * scale
    return {state: value for state, value in output.items() if value}


def charge(state: int) -> int:
    return sum(1 if (i.bit_count() & 1) else -1
               for i in range(16) if state >> i & 1)


def main() -> None:
    cuda = CUDA.read_text()
    assert "if(abs(charge(states[col]))==6){" in cuda
    assert "unsigned col=first+j;long long value=0;" in cuda
    assert "unsigned cell=offset[row]+j;Y[cell]=value;" in cuda
    manifest = json.loads(MANIFEST.read_text())
    binder = json.loads(BINDER.read_text())
    selected11 = json.loads(SELECTED11.read_text())
    assert binder["passed"] and len(manifest["ordered_columns"]) == 38
    entries = manifest["ordered_columns"][:4]
    assert [entry["index"] for entry in entries] == [0, 1, 2, 3]
    source_rows = [source_on_vacuum(entry) for entry in entries]
    assert source_rows == [{6: 30, 9: 30}, {6: 6400, 9: 6400},
                           {6: 5, 9: 5}, {6: 34560, 9: 34560}]

    raw = np.memmap(PBW, dtype="u1", mode="r")
    assert bytes(raw[:8]) == b"OMEGAPB1"
    offset = 64
    states = np.frombuffer(raw, dtype="<u4", count=65536, offset=offset)
    offset += 65536 * 4
    starts = np.frombuffer(raw, dtype="<u4", count=65536, offset=offset)
    offset += 65536 * 4
    sizes = np.frombuffer(raw, dtype="<u4", count=65536, offset=offset)
    offset += 65536 * 4
    matrix_offsets = np.frombuffer(raw, dtype="<u4", count=65536, offset=offset)
    offset += 2 * 65536 * 4
    a = np.frombuffer(raw, dtype="<i8", offset=offset)
    assert list(map(int, states[34481:34483])) == [6, 9]
    assert [int(starts[i]) for i in (34481, 34482)] == [34481, 34481]
    assert [int(sizes[i]) for i in (34481, 34482)] == [2, 2]
    a_raw = [[int(a[int(matrix_offsets[i]) + j]) for j in range(2)]
             for i in (34481, 34482)]
    assert a_raw == [[0, -46080], [-46080, 0]]
    a_normalized = [[x // 256 for x in row] for row in a_raw]
    assert a_normalized == [[0, -180], [-180, 0]]
    assert [charge(6), charge(9)] == [2, -2]

    full_vectors = {}
    needed = set()
    for branch in ("plus", "minus"):
        basis = binder["branches"][branch]["source_kernel_basis"]
        prior = selected11["branches"][branch]["remaining_full38_source_basis"]
        assert len(basis) == 8 and all(len(vec) == 11 for vec in basis)
        assert len(prior) == 11 and all(len(vec) == 38 for vec in prior)
        v = [Fraction(x) for x in basis[0]]
        full = [sum(v[i] * Fraction(prior[i][j]) for i in range(11))
                for j in range(38)]
        full_vectors[branch] = full
        needed.update(j for j, x in enumerate(full) if x)
    all_sources = {entry["index"]: source_on_vacuum(entry)
                   for entry in manifest["ordered_columns"] if entry["index"] in needed}
    branches = {}
    for branch in ("plus", "minus"):
        vec = full_vectors[branch]
        h = [sum(vec[i] * all_sources[i].get(state, 0) for i in needed)
             for state in (6, 9)]
        y = [sum(h[i] * (a_normalized[i][j] + (660 if i == j else 0))
                 for i in range(2)) for j in range(2)]
        assert y == [480 * h[0], 480 * h[1]] and y[0] == y[1]
        branches[branch] = {
            "certified_selected8_basis_index": 0,
            "source_coefficients_full38_nonzero": [[j, str(x)] for j, x in enumerate(vec) if x],
            "vacuum_raw_H_states6_9": [str(x) for x in h],
            "unfiltered_Fhat_states6_9": [str(x) for x in y],
            "projected_GPU_Fhat_states6_9": ["0", "0"],
        }

    result = {
        "schema": "p06-grade10-full-charge-fhat-scope-independent-v1",
        "passed": True,
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in
                         (CUDA, PBW, MANIFEST, BINDER, SELECTED11, NOTE)},
        "source_payloads_sha256": {str((ROOT / e["payload"]).relative_to(ROOT)):
                                   e["payload_sha256"] for e in entries},
        "source_vacuum_matrix_first4_states6_9": [[str(row[s]) for s in (6, 9)]
                                                   for row in source_rows],
        "pbw_state_indices": [34481, 34482],
        "pbw_physical_states": [6, 9],
        "pbw_state_charges": [2, -2],
        "pbw_raw_A_block": a_raw,
        "pbw_normalized_A_block": a_normalized,
        "branches": branches,
        "conclusion": "The saved GPU Fhat stream is the absolute-charge-six projection. "
                      "The unfiltered vacuum-to-charge-two cell on selected8 is recorded "
                      "in both branches. The projected-stream zero rank alone does not "
                      "establish zero full intrinsic nonnull Fhat image.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
