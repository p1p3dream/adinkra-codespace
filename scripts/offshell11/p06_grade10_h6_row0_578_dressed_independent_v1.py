#!/usr/bin/env python3
"""Independent direct Clifford replay of three dressed h6 source cells."""

import hashlib
import json
import struct
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
from p06_grade20_q3_h3_selector_span import exterior_transform

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path, magic):
    blob = path.read_bytes()
    assert blob[:8] == magic
    count = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12 * count
    return dict(struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(count))


producer_path = BASE / "actual-image-curvature-fourform-grade10-h6-row0-578-dressed-three-v1.json"
producer = json.loads(producer_path.read_text())
assert sha(producer_path) == "74b25f71f15647107a750377c98314971bb57218c035c16f04ab9719621ce5f3"
assert producer["passed"]
paths = [BASE / f"actual-image-curvature-fourform-grade14-q3-20100-copy{copy}-common-h4-forward-numerator.bin" for copy in (1, 3)]
sources = []
for path in paths:
    numerator = load(path, b"P06F14O1")
    assert all(v % 64 == 0 for v in numerator.values())
    sources.append({m: v // 64 for m, v in numerator.items()})
split_path = BASE / "actual-image-curvature-fourform-grade18-q3-20100-common-h2-split.bin"
split = load(split_path, b"P06H18J1")
blob = fock.GAMMA.read_bytes()
assert blob[:8] == b"SQPGATE1"
gamma = np.frombuffer(blob, dtype="<i2", count=11 * 32 * 32, offset=72).astype(np.int64).reshape(11, 32, 32)
rotor = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
sources.append(exterior_transform(split, rotor, 16))
assert [len(s) for s in sources] == producer["unit_source_supports"]

states, starts, sizes, offsets, matrix = fock.load_pbw()
reverse = {state: i for i, state in enumerate(states)}
target = 578
coefficients = {}
for intermediate in range(65536):
    row = reverse[intermediate]
    total = 0
    for j in range(sizes[row]):
        col = starts[row] + j
        if states[col] == target:
            raw = matrix[offsets[row] + j]
            assert raw % 256 == 0
            total += raw // 256 + (660 if row == col else 0)
    if total:
        coefficients[intermediate] = total

values = []
participating = []
for source in sources:
    total = 0
    hits = 0
    for mask, coefficient in source.items():
        step, intermediate = fock.direct_term_action(mask, 32768)
        if step and intermediate in coefficients:
            total -= coefficient * step * coefficients[intermediate]
            hits += 1
    values.append(total)
    participating.append(hits)
assert values == producer["raw_target_values"]

primitive = json.loads((BASE / "actual-image-curvature-fourform-grade10-h6-two-rotor-dual-independent-v1.json").read_text())
assert sha(BASE / "actual-image-curvature-fourform-grade10-h6-two-rotor-dual-independent-v1.json") == "9df2a843de901a55118509e5e70f3cf46a7d8782b20b5b7f5ebd31bbbd33531d"
print(primitive.keys())
primitive_values = [324403200, -72483840, 3690086400, -3811737600]
full_row = [0] * 38
for i, value in zip([4, 5, 6, 7, 22, 23, 32], primitive_values + values):
    full_row[i] = value
corrected = json.loads((BASE / "actual-image-curvature-fourform-grade10-h6-corrected-three-row-necessary-binder-v1.json").read_text())
assert sha(BASE / "actual-image-curvature-fourform-grade10-h6-corrected-three-row-necessary-binder-v1.json") == "84002102cf62cd9b8397dbb41f81cd6590f7aeb6d1b92b4c47b71f91a9e0cd0d"
responses = {}
for sign, block in corrected["branches"].items():
    basis = [[Fraction(x) for x in row] for row in block["corrected_full38_source_basis"]]
    response = [sum(v * x for v, x in zip(full_row, row)) for row in basis]
    assert any(response)
    responses[sign] = [str(x) for x in response]

receipt = {
    "schema": "p06-grade10-h6-row0-578-dressed-independent-v1",
    "passed": True,
    "scope": "Independent direct Clifford monomial action and full unfiltered PBW reverse replay of three dressed q3 h6 source cells. Combined with separately audited primitive values, the literal row has rank one on the corrected 22-dimensional source basis in each sign. Same-row h5 ambient zero is separately audited; this receipt alone does not promote a selector gate.",
    "literal_row": [0, 578],
    "dressed_indices": [22, 23, 32],
    "dressed_values": values,
    "direct_clifford_pbw_hits": participating,
    "pbw_reverse_support": len(coefficients),
    "full38_source_row": full_row,
    "corrected22_responses": responses,
    "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in paths + [split_path, fock.GAMMA, fock.PBW, producer_path]},
}
out = BASE / "actual-image-curvature-fourform-grade10-h6-row0-578-dressed-independent-v1.json"
out.write_text(json.dumps(receipt, sort_keys=True, separators=(",", ":")) + "\n")
print(out, sha(out), values)
