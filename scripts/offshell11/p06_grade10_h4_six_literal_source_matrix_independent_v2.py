#!/usr/bin/env python3
"""Factorized-source and full-PBW audit of six all-charge grade-ten h4 rows."""
from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import struct

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
SOURCE = P06 / "actual-image-curvature-fourform-grade10-h4-eleven-source-inventory.json"
PRODUCER = P06 / "actual-image-curvature-fourform-grade10-selected8-h4-input0-fulloutput-v1.json"
CALIBRATION = P06 / "actual-image-curvature-fourform-grade10-h4-eleven-source-dual-target-preflight.json"
SELECTED11 = P06 / "actual-image-curvature-fourform-grade10-h14-two-row-necessary-binder-v1.json"
FINAL = P06 / "actual-image-curvature-fourform-grade10-selected11-all-image-factors-final-binder-v1.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
OUT = P06 / "actual-image-curvature-fourform-grade10-h4-six-literal-source-matrix-independent-v2.json"
INDICES = list(range(10, 16)) + list(range(26, 30)) + [34]
OUTPUTS = [872, 920, 962, 1976, 2018, 2996]


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source(path: Path, expected_magic: bytes) -> dict[int, int]:
    data = path.read_bytes()
    assert data[:8] == expected_magic
    count, = struct.unpack_from("<I", data, 8)
    assert len(data) == 12 + 12 * count
    result = {}
    previous = -1
    for pos in range(12, len(data), 12):
        mask, coefficient = struct.unpack_from("<Iq", data, pos)
        assert mask > previous and coefficient
        result[mask] = coefficient
        previous = mask
    return result


def signed_order(radical: int, active: int) -> int:
    inversions = sum(((active >> i) & 1) * (radical >> (i + 1)).bit_count()
                     for i in range(16))
    return -1 if inversions & 1 else 1


def factorized_unit_numerator(split: dict[int, int], local):
    groups = defaultdict(dict)
    for mask, value in split.items():
        radical, active = mask & 65535, mask >> 16
        occupied, doubled = radical | active, radical & active
        singles = [i for i in range(16) if (occupied ^ doubled) >> i & 1]
        packed = sum(((active >> i) & 1) << j for j, i in enumerate(singles))
        key = occupied, doubled
        groups[key][packed] = groups[key].get(packed, 0) + signed_order(radical, active) * value
    unit = {}
    for (occupied, doubled), entries in groups.items():
        singles = [i for i in range(16) if (occupied ^ doubled) >> i & 1]
        vec = [entries.get(bits, 0) for bits in range(1 << len(singles))]
        for j, i in enumerate(singles):
            a, b, c, d = local[i]
            bit = 1 << j
            for base in range(len(vec)):
                if base & bit:
                    continue
                x, y = vec[base], vec[base | bit]
                vec[base], vec[base | bit] = a * x + b * y, c * x + d * y
        factor = 1 << doubled.bit_count()
        for packed, value in enumerate(vec):
            if not value:
                continue
            radical = active = doubled
            for j, i in enumerate(singles):
                if packed >> j & 1:
                    active |= 1 << i
                else:
                    radical |= 1 << i
            mask = radical | (active << 16)
            assert mask not in unit
            unit[mask] = signed_order(radical, active) * factor * value
    return unit, len(groups)


def pbw_reverse(output: int, pbw, inverse) -> dict[int, int]:
    states, starts, sizes, offsets, matrix = pbw
    target = inverse[output]
    result = {}
    for index, state in enumerate(states):
        shift = target - starts[index]
        if not 0 <= shift < sizes[index]:
            continue
        raw = matrix[offsets[index] + shift]
        assert raw % 256 == 0
        value = raw // 256 + (660 if index == target else 0)
        if value:
            result[state] = value
    return result


def rank(rows: list[list[Fraction]], width: int) -> int:
    basis, pivots = [], []
    for original in rows:
        row = original[:]
        for pivot, prior in zip(pivots, basis):
            if row[pivot]:
                multiplier = row[pivot]
                row = [row[j] - multiplier * prior[j] for j in range(width)]
        pivot = next((j for j, value in enumerate(row) if value), None)
        if pivot is not None:
            divisor = row[pivot]
            basis.append([value / divisor for value in row])
            pivots.append(pivot)
    return len(basis)


def main() -> None:
    assert not OUT.exists()
    inventory, producer, calibration, selected, final = (json.loads(p.read_text()) for p in
        (SOURCE, PRODUCER, CALIBRATION, SELECTED11, FINAL))
    assert all(x["passed"] for x in (inventory, producer, calibration, selected, final))
    assert len(inventory["entries"]) == len(INDICES) == 11
    gamma = np.frombuffer(GAMMA.read_bytes(), dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    h = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    local = [(int(h[i, i]), int(h[i, 16+i]), int(h[16+i, i]),
              int(h[16+i, 16+i])) for i in range(16)]
    assert all(a*d-b*c == 2 for a,b,c,d in local)
    pbw = fock.load_pbw()
    inverse = {state: index for index, state in enumerate(pbw[0])}
    reverse = {out: pbw_reverse(out, pbw, inverse) for out in OUTPUTS + [26898]}
    assert reverse[26898] == {26898: 660, 38433: -660}
    assert right_q.right_charge_input(0) == {32768: -1}
    assert right_q.right_charge_input(54817) == {54816: -2}
    channel_values = []
    channel_meta = []
    calibrated = calibration["rows"][0]["source_values"]
    for index, entry, producer_entry in zip(INDICES, inventory["entries"],
                                            producer["source_channels"]):
        path = ROOT / entry["split_payload"]
        assert sha(path) == entry["split_payload_sha256"]
        magic = {18: b"P06H10J1", 22: b"P06H14J1", 26: b"P06H18J1"}[entry["theta_degree"]]
        split = source(path, magic)
        assert len(split) == entry["split_terms"]
        unit, group_count = factorized_unit_numerator(split, local)
        assert len(unit) == producer_entry["unit_terms"]
        assert group_count == producer_entry["rotor_pair_groups"]
        assert index == producer_entry["full38_source_index"]
        prepared = fock.terms(unit.items())
        output = {}
        for fock_input, right_factor in ((32768, -1), (54816, -2)):
            after = fock.source_action(fock_input, prepared)
            requested = OUTPUTS if fock_input == 32768 else [26898]
            for out in requested:
                numerator = sum(after.get(state, 0) * factor
                                for state, factor in reverse[out].items()) * right_factor
                scale = 1 << (entry["formal_degree"] // 2)
                assert numerator % scale == 0
                output[out] = numerator // scale
        assert output[26898] == calibrated[entry["name"]]
        channel_values.append([output[out] for out in OUTPUTS])
        channel_meta.append({"source_index": index, "name": entry["name"],
                             "split_sha256": sha(path), "split_terms": len(split),
                             "factorized_pair_groups": group_count,
                             "unit_numerator_terms": len(unit),
                             "calibrated_charge_six_row": output[26898]})
        print(index, len(split), len(unit), output[26898], flush=True)
        del unit, prepared
    raw_rows = [[0]*38 for _ in OUTPUTS]
    for c, index in enumerate(INDICES):
        for r in range(len(OUTPUTS)):
            raw_rows[r][index] = channel_values[c][r]
    new_path = P06 / "actual-image-curvature-fourform-grade10-corrected9-h4-six-row-reprojection-preflight-v1.json"
    new = json.loads(new_path.read_text())
    assert new["passed"] and new["full38_raw_source_rows"] == raw_rows
    branches = {}
    for sign in ("plus", "minus"):
        eight = [[Fraction(x) for x in row] for row in
                 final["branches"][sign]["source_kernel_basis"]]
        eleven = [[Fraction(x) for x in row] for row in
                  selected["branches"][sign]["remaining_full38_source_basis"]]
        full = [[sum(eight[r][k] * eleven[k][j] for k in range(11))
                 for j in range(38)] for r in range(8)]
        rows = [[sum(full[r][j] * channel_values[c][i]
                     for c, j in enumerate(INDICES)) for r in range(8)]
                for i in range(6)]
        assert [w["output_state"] for w in producer["branches"][sign]["independent_witness_rows"]] == OUTPUTS
        expected = [[Fraction(x) for x in w["selected8_row"]]
                    for w in producer["branches"][sign]["independent_witness_rows"]]
        assert rows == expected
        assert rank(rows, 8) == 6
        branches[sign] = {"six_literal_output_states": OUTPUTS,
                          "exact_selected8_rows": [[str(x) for x in row] for row in rows],
                          "raw_rank_on_selected8": 6}
    result = {
        "schema": "p06-grade10-h4-six-literal-source-matrix-independent-v2",
        "full38_raw_source_rows": raw_rows,
        "passed": True,
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in
                         (SOURCE, PRODUCER, CALIBRATION, SELECTED11, FINAL, GAMMA, fock.PBW)},
        "channels": channel_meta,
        "new_preflight_sha256": sha(new_path),
        "branches": branches,
        "scope": "Independent pair-factorized split-to-unit rotor and full PBW reverse "
                 "on six unfiltered h4 rows, all11 source channels, with a full 6x38 source-row export and an additional "
                 "archived row54817-to26898 calibration per channel. Raw target rank6 on "
                 "selected8 in both signs. Ambient h3 corrections and selector are separate.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
