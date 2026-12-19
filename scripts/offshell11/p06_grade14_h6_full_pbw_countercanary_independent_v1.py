#!/usr/bin/env python3
"""Disprove the overbroad full-output scope of the grade14 h6 identity."""

import hashlib
import json
import struct
from pathlib import Path

from p06_grade10_h12_a_line_full_pbw_countercanary_independent_v1 import (
    direct_source_action, full_pbw_action,
)
import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRIMARY = BASE / "actual-image-curvature-fourform-grade14-h6-geometric-global-identity.json"
PRIOR_AUDIT = BASE / "actual-image-curvature-fourform-grade14-h6-geometric-global-independent-audit.json"
OUT = BASE / "actual-image-curvature-fourform-grade14-h6-full-pbw-countercanary-independent-v1.json"
NAMES = ("q2-theta18-00010", "q4-theta22-00010",
         "q6-theta26-00010", "q8-theta30-00010")
SCALES = (128, 32, 8, 2)
COEFFICIENTS = (-1, 36, -1584, 192192)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    blob = path.read_bytes()
    count = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12 * count
    return dict(struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(count))


def main():
    combined = {}
    sources = []
    for name, scale, coefficient in zip(NAMES, SCALES, COEFFICIENTS):
        path = BASE / f"actual-image-curvature-fourform-grade14-{name}-h6-forward-numerator.bin"
        sources.append(path)
        for mask, value in read(path).items():
            assert value % scale == 0
            combined[mask] = combined.get(mask, 0) + coefficient * (value // scale)
    combined = {mask: value for mask, value in combined.items() if value}
    assert len(combined) == 16384
    pbw = fock.load_pbw()
    inverse = {state: index for index, state in enumerate(pbw[0])}
    charge = right_q.right_charge_input(0)
    assert charge == {32768: -1}
    after = {}
    for state, coefficient in charge.items():
        for output, value in direct_source_action(state, sorted(combined.items())).items():
            after[output] = after.get(output, 0) + coefficient * value
    assert after == {2: 2007040, 32771: 917504}, after
    full = full_pbw_action(after, pbw, inverse)
    assert full == {2: 1324646400, 32771: 605552640}, full
    assert {abs(fock.charge(state)) for state in full} == {1}
    assert not {state: value for state, value in full.items()
                if abs(fock.charge(state)) == 6}
    report = {
        "schema": "p06-grade14-h6-full-pbw-countercanary-independent-v1",
        "passed": True,
        "input": 0,
        "right_q": sorted(charge.items()),
        "after_T": sorted(after.items()),
        "unfiltered_full_Fhat_output": sorted(full.items()),
        "absolute_output_charge": 1,
        "charge_six_projection": [],
        "bindings": {str(path.relative_to(ROOT)): sha(path) for path in
                     (PRIMARY, PRIOR_AUDIT, fock.PBW, *sources)},
        "scope": "Both historical all-input zero receipts applied a |charge|=6 output filter. Their literal charge-six projections remain valid; the asserted full-Fhat all-input identity is false. Other grade14 selected charge-six rows and correction-clean necessary gates are not invalidated by this input0 countercanary.",
    }
    assert not OUT.exists()
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
