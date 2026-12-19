#!/usr/bin/env python3
"""Independent recursive local-pair dual for all h14 row27031-to5739 sources."""

import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade14_h8_q1_dual_target_probe import allowed_masks
from p06_grade10_h12_full21_row0_2_dual_independent_v1 import formal_source

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = BASE / "actual-image-curvature-fourform-grade10-full38-source-manifest.json"
INVENTORY = BASE / "actual-image-curvature-fourform-grade10-h14-actual-source-jets-on-h12-kernel-v1.json"
SELECTED = BASE / "actual-image-curvature-fourform-grade10-h10-row1-3-h12-joint-selected-binder-v1.json"
SOURCE = BASE / "actual-image-curvature-fourform-grade10-full38-stream-rank.json"
LINE = BASE / "actual-image-curvature-fourform-grade10-h12-h14-common-jet-kernel-image-v1.json"
PRODUCER = BASE / "actual-image-curvature-fourform-grade10-h14-full17-row27031-5739-dual-v1.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
OUT = BASE / "actual-image-curvature-fourform-grade10-h14-full17-row27031-5739-independent-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def ordering_sign(radical, active):
    inversions = sum(((active >> i) & 1) * (radical >> (i + 1)).bit_count()
                     for i in range(16))
    return -1 if inversions & 1 else 1


def recursive_tensor(vector, matrices, bit=0):
    if bit == len(matrices):
        return vector
    half = len(vector) // 2
    lower = recursive_tensor(vector[0::2], matrices, bit + 1)
    upper = recursive_tensor(vector[1::2], matrices, bit + 1)
    a, b, c, d = matrices[bit]
    output = [0] * len(vector)
    for i in range(half):
        output[2 * i] = a * lower[i] + b * upper[i]
        output[2 * i + 1] = c * lower[i] + d * upper[i]
    return output


def local_map(records, local, radical_filter=None):
    groups = defaultdict(dict)
    for mask, value in records.items():
        radical, active = mask & 65535, mask >> 16
        occupied, doubled = radical | active, radical & active
        singles = [i for i in range(16) if ((occupied ^ doubled) >> i) & 1]
        packed = sum(((active >> i) & 1) << j for j, i in enumerate(singles))
        key = (occupied, doubled)
        group = groups[key]
        group[packed] = group.get(packed, 0) + ordering_sign(radical, active) * value
    output = {}
    for (occupied, doubled), group in groups.items():
        singles = [i for i in range(16) if ((occupied ^ doubled) >> i) & 1]
        vector = [group.get(i, 0) for i in range(1 << len(singles))]
        transformed = recursive_tensor(vector, [local[i] for i in singles])
        for packed, value in enumerate(transformed):
            if not value:
                continue
            radical = active = doubled
            for j, i in enumerate(singles):
                if (packed >> j) & 1:
                    active |= 1 << i
                else:
                    radical |= 1 << i
            if radical_filter is not None and radical.bit_count() != radical_filter:
                continue
            mask = radical | (active << 16)
            assert mask not in output
            output[mask] = (1 << doubled.bit_count()) * ordering_sign(radical, active) * value
    return output


def exact_rank(rows):
    matrix = [[Fraction(x) for x in row] for row in rows]
    if not matrix:
        return 0
    pivot = 0
    for col in range(len(matrix[0])):
        hit = next((row for row in range(pivot, len(matrix)) if matrix[row][col]), None)
        if hit is None:
            continue
        matrix[pivot], matrix[hit] = matrix[hit], matrix[pivot]
        divisor = matrix[pivot][col]
        matrix[pivot] = [x / divisor for x in matrix[pivot]]
        for row in range(pivot + 1, len(matrix)):
            scale = matrix[row][col]
            if scale:
                matrix[row] = [x - scale * y for x, y in zip(matrix[row], matrix[pivot])]
        pivot += 1
        if pivot == len(matrix):
            break
    return pivot


def main():
    assert not OUT.exists()
    manifest, inventory, selected, source, line, producer = [json.loads(path.read_text())
        for path in (MANIFEST, INVENTORY, SELECTED, SOURCE, LINE, PRODUCER)]
    assert all(item["passed"] for item in (manifest, inventory, selected, source, line, producer))
    assert len(inventory["active_h14_sources"]) == 17
    states, starts, sizes, offsets, matrix = fock.load_pbw()
    output_index = states.index(5739)
    reverse = []
    for source_index, state in enumerate(states):
        j = output_index - starts[source_index]
        if not 0 <= j < sizes[source_index]:
            continue
        raw = matrix[offsets[source_index] + j]
        assert raw % 256 == 0
        coefficient = raw // 256 + (660 if source_index == output_index else 0)
        if coefficient:
            reverse.append((state, coefficient))
    assert reverse == [(5739, 660), (10647, 660)]
    right = right_q.right_charge_input(27031)
    assert right == {27030: -2, 59799: 1}
    blob = GAMMA.read_bytes()
    assert blob[:8] == b"SQPGATE1"
    gamma = np.frombuffer(blob, dtype="<i2", count=11 * 32 * 32, offset=72).astype(np.int64).reshape(11, 32, 32)
    clifford = gamma[0] @ (gamma[1] + gamma[6])
    local = []
    for matrix32 in (np.eye(32, dtype=np.int64) + clifford,
                     np.eye(32, dtype=np.int64) - clifford):
        local.append([(int(matrix32[i, i]), int(matrix32[i, 16 + i]),
                       int(matrix32[16 + i, i]), int(matrix32[16 + i, 16 + i]))
                      for i in range(16)])
    duals = {}
    row = [0] * 38
    supports = []
    for block in inventory["active_h14_sources"]:
        index, n = block["source_index"], block["radical_degree"]
        item = manifest["ordered_columns"][index]
        degree = item["formal_degree"]
        key = degree, n
        if key not in duals:
            unit = defaultdict(int)
            for initial, qfactor in right.items():
                for middle, ffactor in reverse:
                    for mask in allowed_masks(initial, middle, degree):
                        factor, target = fock.direct_term_action(mask, initial)
                        if factor:
                            assert target == middle
                            unit[mask] += qfactor * ffactor * factor
            unit = {mask: value for mask, value in unit.items() if value}
            split = local_map(unit, local[0], n)
            duals[key] = local_map(split, local[1])
        formal = formal_source(item)
        numerator = sum(value * duals[key].get(mask, 0) for mask, value in formal.items())
        divisor = 1 << (degree // 2 + 1)
        assert numerator % divisor == 0
        row[index] = numerator // divisor
        supports.append({"source_index": index, "formal_support": len(formal),
                         "dual_support": len(duals[key]), "raw_row_value": row[index]})
        print(index, row[index], flush=True)
    assert row == producer["full38_raw_target_row"]
    branch_results = {}
    for branch in ("plus", "minus"):
        basis = [[Fraction(x) for x in vector]
                 for vector in selected["branches"][branch]["remaining_source_basis"]]
        assert len(basis) == 13 and exact_rank(basis) == 13
        projected = [sum(row[i] * vector[i] for i in range(38)) for vector in basis]
        image = [[sum(Fraction(witness["row"][i]) * vector[i] for i in range(38))
                  for vector in basis]
                 for witness in source["branches"][branch]["image_witnesses"]]
        assert exact_rank(image) == 3 and exact_rank([projected]) == 1
        assert exact_rank(image + [projected]) == 4
        line_response = sum(row[i] * line["branches"][branch]["primitive_full38_source_line"][i]
                            for i in range(38))
        assert line_response == producer["branches"][branch]["common_jet_kernel_line_response"] == 0
        branch_results[branch] = {"raw_row_rank_on_selected13": 1,
                                  "nonnull_image_rank_on_raw_row_kernel": 3,
                                  "common_line_response": line_response}
    report = {
        "schema": "p06-grade10-h14-full17-row27031-5739-independent-v1",
        "passed": True,
        "source_rows": supports,
        "branches": branch_results,
        "one_source_doubling_mutation": {"source_index": 4,
                                          "raw_row_delta": row[4]},
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (MANIFEST, INVENTORY, SELECTED, SOURCE, LINE, PRODUCER, GAMMA, fock.PBW)},
        "scope": "Independent recursive local-pair transpose, cyclic/D5 formal reconstruction, full PBW output5739 row and right-Q input27031 replay on all17 possible h14 blocks. Exact selected13D row rank one, normalized-nonnull image rank three on its kernel, and zero response on the common h12/h14 source-jet line. Ambient h13 correction is separate; no selector inference.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
