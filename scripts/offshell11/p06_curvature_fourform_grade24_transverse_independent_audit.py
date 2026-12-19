#!/usr/bin/env python3
"""Audit the contragredient 10002 source and complete transverse grade-24 join."""

from __future__ import annotations

import hashlib
import json
import struct
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from generate_level18_direct_kernels import WEIGHTS
from p06_psi_gamma_traceless_highest import source_step
from p06_curvature_fourform_theta28_scalar_gate import sign


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
RUN = BASE / "curvature-fourform-grade24-transverse-stream-v1"
NAMES = ("q0-theta24", "q2-theta28-00010", "q2-theta28-10002")


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sparse(path: Path, magic: bytes) -> dict[int, int]:
    blob = path.read_bytes()
    assert blob[:8] == magic
    count = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12 * count
    return dict(struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(count))


def stream(name: str) -> tuple[int, list[dict[int, int]]]:
    blob = (RUN / f"{name}.bin").read_bytes()
    assert blob[:8] == b"P06GAV1\0"
    cells, _ = struct.unpack_from("<II", blob, 8)
    at = 16
    channels = []
    for _ in range(4):
        count = struct.unpack_from("<I", blob, at)[0]
        at += 4
        channel = {}
        for _ in range(count):
            cell, value = struct.unpack_from("<Iq", blob, at)
            at += 12
            assert cell < cells and value and cell not in channel
            channel[cell] = value
        channels.append(channel)
    assert at == len(blob)
    return cells, channels


def weight(mask: int) -> tuple[int, ...]:
    return tuple(sum(WEIGHTS[i][axis] for i in range(32) if mask & (1 << i))
                 for axis in range(5))


def metric(index: int) -> int:
    return 1 if ((index & 21).bit_count() + index.bit_count()) & 1 else -1


def main() -> None:
    source_path = BASE / "actual-image-curvature-fourform-grade24-10002-source.json"
    source = json.loads(source_path.read_text())
    seed_path = ROOT / "data/eleven_dimensional_spinor_bridge/level28_10002_highest_weight_kernel_v1.sparse"
    seed = sparse(seed_path, b"P0610028")
    assert sha(seed_path) == source["theta28_seed_sha256"]
    assert len(seed) == 7 and {weight(mask) for mask in seed} == {(4, 2, 2, 2, 2)}
    descendant = defaultdict(int)
    for word, factor in source["transverse210_lowering_paths"]:
        state = seed
        for root in word:
            state = source_step(state, root)
        for mask, value in state.items():
            descendant[mask] += factor * value
    descendant = {mask: value for mask, value in descendant.items() if value}
    assert len(descendant) == 44 and {weight(mask) for mask in descendant} == {(2, 2, 2, 2, 0)}
    assert descendant[536870907] == -3
    assert all(not source_step(descendant, root, True) for root in range(4))

    # B5 longest Weyl element acts by charge conjugation and label reversal.
    opposite = {}
    for mask, value in descendant.items():
        target = int(f"{mask:032b}"[::-1], 2)
        phase = 1  # Reversing 28 exterior labels has even parity.
        for i in range(32):
            if mask & (1 << i):
                phase *= sign(i)
        opposite[target] = phase * value
    assert len(opposite) == 44 and {weight(mask) for mask in opposite} == {(-2, -2, -2, -2, 0)}
    assert all(not source_step(opposite, root) for root in range(4))

    payload_path = BASE / "actual-image-curvature-fourform-grade24-10002-transverse.bin"
    payload = sparse(payload_path, b"P06PSGH1")
    assert sha(payload_path) == source["payload_sha256"]
    expected = {}
    phases = set()
    for theta, value in opposite.items():
        input_mask = theta ^ 0xFFFFFFFF
        formal = int(f"{input_mask:032b}"[::-1], 2)
        assert input_mask.bit_count() == formal.bit_count() == 4
        phase = -1 if (sum(i for i in range(32) if formal & (1 << i)) + 10) & 1 else 1
        for i in range(32):
            if formal & (1 << i):
                phase *= sign(i)
        adapter = 1  # (-1)^(4*3/2)=+1.
        for i in range(32):
            if input_mask & (1 << i):
                adapter *= metric(i if i < 16 else 31 - i)
        phases.add(phase * adapter)
        expected[input_mask] = value * phase * adapter
    assert phases == {1} and payload == expected

    data = [stream(name) for name in NAMES]
    assert all(cells == 1312584 for cells, _ in data)
    assert all(not channels[1] and not channels[2] for _, channels in data)
    n = [channels[3] for _, channels in data]
    assert all(3 * n[0].get(cell, 0) + 2 * n[1].get(cell, 0) == 0
               for cell in set(n[0]) | set(n[1]))
    assert [column.get(10607, 0) for column in n] == [133120, -199680, -37440]
    assert [column.get(11969, 0) for column in n] == [0, 0, 58240]
    image = [channels[0] for _, channels in data]
    assert 3 * image[0].get(90876, 0) + 2 * image[1].get(90876, 0) == -6842880

    pbw_path = ROOT / "results/primitive_scalar_pbw_v2/device.json.bin"
    pbw = pbw_path.read_bytes()
    assert pbw[:8] == b"OMEGAPB1"
    states = struct.unpack_from("<65536I", pbw, 64)

    def fock_weight(mask: int) -> tuple[int, ...]:
        return tuple(sum(WEIGHTS[i][axis] for i in range(16) if mask & (1 << i))
                     for axis in range(5))

    counts = Counter((mask.bit_count(), fock_weight(mask)) for mask in states)
    target = (2, 2, 2, 2, 0)
    coverage = {}
    for shift in range(-16, 17, 2):
        coverage[shift] = sum(multiple * counts.get((degree + shift,
                                tuple(a + b for a, b in zip(lam, target))), 0)
                              for (degree, lam), multiple in counts.items())
    assert {shift: count for shift, count in coverage.items() if count} == {2: 1312584}

    seal_path = BASE / "actual-image-curvature-fourform-grade24-transverse-join.json"
    seal = json.loads(seal_path.read_text())
    assert seal["passed"] and seal["four_mode_byte_identical_json_and_sparse"]
    assert seal["sanitizer_errors"] == 0 and seal["constrained_transverse_kernel"] == [3, 2, 0]
    for relative, expected_hash in seal["input_sha256"].items():
        assert sha(ROOT / relative) == expected_hash

    inputs = [source_path, seed_path, payload_path, pbw_path, seal_path]
    inputs += [RUN / f"{name}.bin" for name in NAMES]
    receipt = {
        "schema": "p06-curvature-fourform-grade24-transverse-independent-audit-v1",
        "passed": True,
        "longest_weyl_weight_transfer": [[2, 2, 2, 2, 0], [-2, -2, -2, -2, 0]],
        "exact_cyclic_phase_products": [1],
        "complete_weight_degree_shift_cells": {"2": 1312584},
        "M_plus_minus_zero": True,
        "N_old_exact_kernel": [3, 2, 0],
        "N_old_separating_rows": [[133120, -199680, -37440], [0, 0, 58240]],
        "Fhat_kernel_first_nonzero": [90876, -6842880],
        "scope": "Generic-nonnull transverse Spin10 210 only. The new 10002 coefficient is forced zero here. Longitudinal120, null physical84, and a global equation/gauge presentation remain open.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in inputs},
    }
    output = BASE / "actual-image-curvature-fourform-grade24-transverse-independent-audit.json"
    output.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(output))


if __name__ == "__main__":
    main()
