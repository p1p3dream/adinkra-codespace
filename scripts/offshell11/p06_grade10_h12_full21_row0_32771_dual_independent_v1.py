#!/usr/bin/env python3
"""Independent sibling pair-factorized dual row for all 21 grade10 h12 sources."""

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
from p06_grade14_h8_q1_dual_target_probe import allowed_masks
from p06_grade16_aux_hook_independent_audit import parse, reconstruct
from p06_grade18_hook_common_parameter_jets import formal_from_theta
from p06_psi_gamma_traceless_highest import source_step

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
MANIFEST = BASE / "actual-image-curvature-fourform-grade10-full38-source-manifest.json"
HEIGHTS = BASE / "actual-image-curvature-fourform-grade10-remaining-height-independent-inventory-v2.json"
PRE = BASE / "actual-image-curvature-fourform-grade10-h12-source-guided-preflight-v1.json"
FULL_LINE = BASE / "actual-image-curvature-fourform-grade10-h12-full38-source-line-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-full21-row0-32771-dual-independent-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sign(radical, active):
    return -1 if sum(((active >> i) & 1) * (radical >> (i + 1)).bit_count()
                     for i in range(16)) & 1 else 1


def transform(records, local, radical_filter=None):
    groups = defaultdict(dict)
    for mask, value in records.items():
        radical, active = mask & 65535, mask >> 16
        occupied, doubled = radical | active, radical & active
        singles = [i for i in range(16) if (occupied ^ doubled) >> i & 1]
        packed = sum(((active >> i) & 1) << j for j, i in enumerate(singles))
        key = (occupied, doubled)
        groups[key][packed] = groups[key].get(packed, 0) + sign(radical, active) * value
    result = {}
    for (occupied, doubled), entries in groups.items():
        singles = [i for i in range(16) if (occupied ^ doubled) >> i & 1]
        vec = [entries.get(packed, 0) for packed in range(1 << len(singles))]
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
            if radical_filter is not None and doubled.bit_count() + len(singles) - packed.bit_count() != radical_filter:
                continue
            radical = active = doubled
            for j, i in enumerate(singles):
                if packed >> j & 1:
                    active |= 1 << i
                else:
                    radical |= 1 << i
            mask = radical | (active << 16)
            assert mask not in result
            result[mask] = factor * sign(radical, active) * value
    return result


def formal_source(item):
    path = ROOT / item["payload"]
    assert sha(path) == item["payload_sha256"]
    theta = item["theta_degree"]
    positive = reconstruct(parse(path, b"P06PSGH1"), theta, -1)
    for root in (2, 1, 0):
        positive = source_step(positive, root, False)
    return formal_from_theta(positive, theta)


def main():
    assert not OUT.exists()
    manifest = json.loads(MANIFEST.read_text())
    heights = json.loads(HEIGHTS.read_text())
    pre = json.loads(PRE.read_text())
    full_line = json.loads(FULL_LINE.read_text())
    assert all(x["passed"] for x in (manifest, heights, pre, full_line))
    candidates = heights["h12_candidate_blocks"]
    assert len(candidates) == 21
    states, starts, sizes, offsets, matrix = fock.load_pbw()
    inverse = {state: index for index, state in enumerate(states)}
    output_index = inverse[32771]
    reverse = []
    for index, state in enumerate(states):
        for j in range(sizes[index]):
            pos = starts[index] + j
            if pos != output_index:
                continue
            raw = matrix[offsets[index] + j]
            assert raw % 256 == 0
            factor = raw // 256 + (660 if pos == index else 0)
            if factor:
                reverse.append((state, factor))
    assert reverse == [(32771, 660)], reverse
    gamma_blob = GAMMA.read_bytes()
    assert gamma_blob[:8] == b"SQPGATE1"
    gamma = np.frombuffer(gamma_blob, dtype="<i2", count=11 * 32 * 32, offset=72).astype(np.int64).reshape(11, 32, 32)
    clifford = gamma[0] @ (gamma[1] + gamma[6])
    matrices = (np.eye(32, dtype=np.int64) + clifford,
                np.eye(32, dtype=np.int64) - clifford)
    local = []
    for matrix32 in matrices:
        local.append([(int(matrix32[i, i]), int(matrix32[16 + i, i]),
                       int(matrix32[i, 16 + i]), int(matrix32[16 + i, 16 + i]))
                      for i in range(16)])
    assert all(a * d - b * c == 2 for x in local for a, b, c, d in x)
    duals = {}
    dual_supports = {}
    for block in candidates:
        index, n = block["source_index"], block["radical_degree"]
        item = manifest["ordered_columns"][index]
        degree = item["formal_degree"]
        key = (degree, n)
        if key in duals:
            continue
        unit = {}
        for mask in allowed_masks(32768, 32771, degree):
            factor, target = fock.direct_term_action(mask, 32768)
            if factor:
                assert target == 32771
                unit[mask] = -660 * factor
        split = transform(unit, local[0], n)
        formal = transform(split, local[1])
        assert unit and split and formal
        duals[key] = formal
        dual_supports[key] = {"unit": len(unit), "split": len(split), "formal": len(formal)}
        print("dual", key, dual_supports[key], flush=True)
    values = {}
    source_rows = []
    for block in candidates:
        index, n = block["source_index"], block["radical_degree"]
        item = manifest["ordered_columns"][index]
        degree = item["formal_degree"]
        formal = formal_source(item)
        assert formal and all(mask.bit_count() == degree for mask in formal)
        dual = duals[(degree, n)]
        numerator = sum(coefficient * dual.get(mask, 0) for mask, coefficient in formal.items())
        divisor = 1 << (degree // 2 + 1)
        assert numerator % divisor == 0, (index, numerator, divisor)
        value = numerator // divisor
        values[index] = value
        source_rows.append({"index": index, "name": item["name"],
                            "formal_degree": degree, "radical_degree": n,
                            "formal_support": len(formal), "dual_support": dual_supports[(degree, n)],
                            "raw_row_value": value,
                            "cyclic_payload_sha256": item["payload_sha256"]})
        print("source", index, value, flush=True)
    assert len(values) == 21
    line_responses = {}
    for branch, entry in full_line["branches"].items():
        coordinates = {x["index"]: x["coefficient"] for x in entry["nonzero_channel_coordinates"]}
        line_responses[branch] = sum(value * coordinates.get(index, 0) for index, value in values.items())
    report = {"schema": "p06-grade10-h12-full21-row0-32771-dual-independent-v1",
              "passed": True, "input": 0, "output": 32771,
              "source_rows": source_rows, "full38_line_responses": line_responses,
              "normalization": "full PBW reverse row32771 diagonal660; right-Q vacuum gives state32768:-1; pair-factorized H transpose, N-filter, Hinv transpose, divide by 2^(formal_degree/2+1)",
              "bindings": {str(path.relative_to(ROOT)): sha(path) for path in
                           (MANIFEST, HEIGHTS, PRE, FULL_LINE, GAMMA, fock.PBW)},
              "scope": "Exact one literal full-Fhat raw target row0 to32771 on all21 h12 candidate source blocks. The formal source is reconstructed from each frozen cyclic payload at the common physical parameter, and dual exterior transport is independently pair-factorized. Ambient h11 correction and complete h10 selector quotient remain separate."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
