#!/usr/bin/env python3
"""Independently test the h12 A-line against unfiltered full PBW rows."""

import hashlib
import json
import struct
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OURS = BASE / "actual-image-curvature-fourform-grade10-h12-a-line-unit-independent-v1.bin"
THEIRS = BASE / "actual-image-curvature-fourform-grade10-h12-a-only-unit-v1.bin"
PRODUCER = BASE / "actual-image-curvature-fourform-grade10-h12-a-only-global-target-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-a-line-full-pbw-countercanary-independent-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    blob = path.read_bytes()
    count = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12 * count
    return dict(struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(count))


def direct_source_action(state, records):
    out = {}
    for mask, coefficient in records:
        value, target = fock.direct_term_action(mask, state)
        if value:
            out[target] = out.get(target, 0) + coefficient * value
    return {key: value for key, value in out.items() if value}


def full_pbw_action(after, pbw, inverse):
    states, starts, sizes, offsets, matrix = pbw
    result = {}
    for state, value in after.items():
        index = inverse[state]
        first, size = starts[index], sizes[index]
        for j in range(size):
            output_index = first + j
            numerator = matrix[offsets[index] + j]
            assert numerator % 256 == 0
            factor = numerator // 256 + (660 if output_index == index else 0)
            if factor:
                output_state = states[output_index]
                result[output_state] = result.get(output_state, 0) + value * factor
    return {key: value for key, value in result.items() if value}


def main():
    ours, theirs = read(OURS), read(THEIRS)
    assert len(ours) == len(theirs) == 16384
    assert ours.keys() == theirs.keys()
    assert all(theirs[mask] * (1 << (mask.bit_count() // 2)) == 2 * ours[mask]
               for mask in ours)
    pbw = fock.load_pbw()
    inverse = {state: index for index, state in enumerate(pbw[0])}
    assert len(inverse) == 65536
    input_state = 0
    charge = right_q.right_charge_input(input_state)
    assert charge == {32768: -1}, charge
    after = {}
    records = sorted(theirs.items())
    for state, coefficient in charge.items():
        for target, value in direct_source_action(state, records).items():
            after[target] = after.get(target, 0) + coefficient * value
    after = {key: value for key, value in after.items() if value}
    assert after == {2: 4515840000, 32771: -2064384000}, after
    full = full_pbw_action(after, pbw, inverse)
    assert full == {2: 2980454400000, 32771: -1362493440000}, full
    assert {abs(fock.charge(state)) for state in full} == {1}
    filtered = {state: value for state, value in full.items()
                if abs(fock.charge(state)) == 6}
    assert not filtered
    assert json.loads(PRODUCER.read_text())["passed"]
    report = {
        "schema": "p06-grade10-h12-a-line-full-pbw-countercanary-independent-v1",
        "passed": True,
        "input": input_state,
        "right_q": sorted(charge.items()),
        "after_T": sorted(after.items()),
        "full_Fhat_output": sorted(full.items()),
        "absolute_output_charge": 1,
        "charge_six_projection": [],
        "unit_normalization": "producer(mask)*2^(formal_degree/2)=2*independent(mask) on all 16384 masks",
        "bindings": {str(path.relative_to(ROOT)): sha(path) for path in
                     (OURS, THEIRS, PRODUCER, fock.PBW)},
        "scope": "The producer's all-input zero is only its |charge|=6 projection. Full PBW output is nonzero already at input0. This countercanary does not settle ambient h11 correction or selector compatibility.",
    }
    assert not OUT.exists()
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
