#!/usr/bin/env python3
"""Independent full ABI and exterior-expansion audit of the unit spin rotor."""

from __future__ import annotations

import hashlib
import itertools
import json
import struct
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
OMEGA = ROOT / "results/primitive_degree16_scalar_v1/device.json.bin"
INPUT = BASE / "actual-image-curvature-fourform-grade24-selector-weight-preflight.bin"
OUTPUT = BASE / "actual-image-curvature-fourform-grade24-unit-spin-rotor-bridge.bin"
GATE = BASE / "actual-image-curvature-fourform-grade24-unit-spin-rotor-bridge.json"
RECEIPT = BASE / "actual-image-curvature-fourform-grade24-rotor-independent-audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_groups(path: Path, magic: bytes, has_scale: bool) -> tuple[int, dict[int, dict[int, int]]]:
    blob = path.read_bytes()
    assert blob[:8] == magic
    offset = 8
    scale = struct.unpack_from("<I", blob, offset)[0] if has_scale else 1
    offset += 4 if has_scale else 0
    groups = {}
    for expected in (3, 5, 7):
        h, count = struct.unpack_from("<II", blob, offset)
        offset += 8
        assert h == expected
        entries = [struct.unpack_from("<Iq", blob, offset + 12 * i) for i in range(count)]
        offset += 12 * count
        assert entries == sorted(entries) and len({m for m, _ in entries}) == count
        groups[h] = dict(entries)
    assert offset == len(blob)
    return scale, groups


def exterior(mask: int, value: int, rows: list[list[tuple[int, int]]], scale: int) -> dict[int, int]:
    labels = [i for i in range(32) if mask >> i & 1]
    out = {}
    for choice in itertools.product((0, 1), repeat=len(labels)):
        selected = [rows[label][side] for label, side in zip(labels, choice)]
        target_labels = [x for x, _ in selected]
        if len(set(target_labels)) != len(target_labels):
            continue
        inversions = sum(target_labels[i] > target_labels[j]
                         for i in range(len(target_labels)) for j in range(i + 1, len(target_labels)))
        coefficient = value * (scale // (1 << (len(labels) // 2)))
        for _, factor in selected:
            coefficient *= factor
        if inversions & 1:
            coefficient = -coefficient
        target = sum(1 << i for i in target_labels)
        out[target] = out.get(target, 0) + coefficient
    return {m: v for m, v in out.items() if v}


def main() -> None:
    gate = json.loads(GATE.read_text())
    assert gate["passed"] and gate["output_payload_sha256"] == sha(OUTPUT)
    gb = GAMMA.read_bytes()
    assert gb[:8] == b"SQPGATE1"
    gamma = np.frombuffer(gb, dtype="<i2", count=11 * 32 * 32, offset=72).astype(np.int64).reshape(11, 32, 32)
    eye = np.eye(32, dtype=np.int64)
    h = eye + gamma[0] @ (gamma[1] + gamma[6])
    hinv = eye - gamma[0] @ (gamma[1] + gamma[6])
    assert np.array_equal(hinv @ h, 2 * eye)
    c = np.zeros((32, 32), dtype=np.int64)
    for i in range(32):
        c[i, 31 - i] = -1 if (i & 21).bit_count() & 1 else 1
    assert np.array_equal(h.T @ c @ h, 2 * c)
    assert np.array_equal(h.T @ (c @ gamma[0]) @ h, 2 * c @ (gamma[1] + gamma[6]))
    for i in range(11):
        transported = hinv @ gamma[i] @ h
        expected = (2 * (gamma[1] + gamma[6]) if i == 0 else
                    -gamma[0] + gamma[1] - gamma[6] if i == 1 else
                    -gamma[0] - gamma[1] + gamma[6] if i == 6 else 2 * gamma[i])
        assert np.array_equal(transported, expected)
    qsplit = np.zeros((32, 32), dtype=np.int64)
    qcanonical = np.zeros((32, 32), dtype=np.int64)
    for i in range(16):
        c_i = -1 if (i & 5).bit_count() & 1 else 1
        qsplit[i, 31 - i] = -c_i
        qsplit[31 - i, i] = c_i
        sigma = -1 if i.bit_count() & 1 else 1
        metric = 1 if ((i & 21).bit_count() + i.bit_count()) & 1 else -1
        qcanonical[i, 31 - i] = 2 * sigma * metric
        qcanonical[31 - i, i] = -2 * sigma * metric
    assert np.array_equal(h @ qsplit @ h.T, qcanonical)

    input_scale, source = read_groups(INPUT, b"P06A4H01", False)
    output_scale, archived = read_groups(OUTPUT, b"P06A4U01", True)
    assert input_scale == 1 and output_scale == 16
    columns = [[(i, int(h[i, old])) for i in range(32) if h[i, old]] for old in range(32)]
    assert all(len(column) == 2 and all(abs(value) == 1 for _, value in column) for column in columns)
    checked = 0
    for hweight in (3, 5, 7):
        rebuilt = {}
        for mask, value in source[hweight].items():
            for target, coefficient in exterior(mask, value, columns, output_scale).items():
                rebuilt[target] = rebuilt.get(target, 0) + coefficient
            checked += 1
        rebuilt = {m: v for m, v in rebuilt.items() if v}
        assert rebuilt == archived[hweight]
        assert len(rebuilt) == gate["unit_h_sizes"][str(hweight)]

    ob = OMEGA.read_bytes()
    assert ob[:8] == b"OMEGA161"
    count = struct.unpack_from("<I", ob, 280)[0]
    masks = np.frombuffer(ob, dtype="<u4", count=count, offset=284)
    vals = np.frombuffer(ob, dtype="<i8", count=count, offset=284 + 4 * count)
    omega = {int(m): int(v) for m, v in zip(masks, vals) if v}
    # Independent selected-coordinate contraction of Lambda^16(H) Omega.
    selected = [x[0] for x in gate["primitive_scalar_canaries"][:2]]
    selected += [x[0] for x in gate["primitive_scalar_canaries"][16:18]]
    row_options = [[(j, int(h[row, j])) for j in range(32) if h[row, j]] for row in range(32)]
    omega_checks = []
    for target in selected:
        numerator = 0
        positions = [i for i in range(32) if target >> i & 1]
        for choice in itertools.product((0, 1), repeat=16):
            picked = [row_options[row][side] for row, side in zip(positions, choice)]
            labels = [x for x, _ in picked]
            if len(set(labels)) != 16:
                continue
            factor = omega.get(sum(1 << x for x in labels), 0)
            if not factor:
                continue
            for _, coefficient in picked:
                factor *= coefficient
            if sum(labels[i] > labels[j] for i in range(16) for j in range(i + 1, 16)) & 1:
                factor = -factor
            numerator += factor
        assert numerator == 256 * omega.get(target, 0)
        omega_checks.append([target, numerator])
    receipt = {
        "schema": "p06-grade24-unit-rotor-independent-audit-v1",
        "passed": True,
        "metric_and_charge_checks": 1024,
        "gamma_covariance_checks": 11264,
        "q_bivector_checks": 1024,
        "full_exterior_source_terms_reexpanded": checked,
        "unit_h_sizes": {str(hweight): len(archived[hweight]) for hweight in (3, 5, 7)},
        "primitive_selected_canaries": omega_checks,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (GAMMA, OMEGA, INPUT, OUTPUT, GATE)},
        "scope": "Complete independent exterior expansion and unit-rotor q/gamma ABI; no F(1), M/N, or selector result.",
    }
    RECEIPT.write_text(json.dumps(receipt, sort_keys=True, indent=2) + "\n")
    print(sha(RECEIPT))


if __name__ == "__main__":
    main()
