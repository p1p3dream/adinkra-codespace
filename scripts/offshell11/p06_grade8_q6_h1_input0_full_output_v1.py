#!/usr/bin/env python3
"""All-charge input-zero target preflight for the unique grade-eight h1 jet."""

import hashlib
import json
import struct
import math
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade10_h12_full21_row0_2_dual_independent_v1 import transform
from p06_grade10_h14_idx4_full_output_stream_v1 import full_pbw, output_hash


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
JET = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-filtered-jet-v1.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
UNIT = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-unit-numerator-v1.bin"
OUT = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-input0-full-output-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    blob = path.read_bytes()
    assert blob[:8] == b"P06H8J01"
    count = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12*count
    return dict(struct.iter_unpack("<Iq", blob[12:]))


def main():
    assert not UNIT.exists() and not OUT.exists()
    jet = json.loads(JET.read_text())
    assert jet["passed"] and jet["radical_degree"] == 1 and jet["formal_degree"] == 12
    split_path = ROOT / jet["split_payload"]
    assert sha(split_path) == jet["split_sha256"]
    split = read(split_path)
    assert len(split) == jet["split_support"] == 204
    blob = GAMMA.read_bytes()
    gamma = np.frombuffer(blob, dtype="<i2", count=11*32*32, offset=72).astype(np.int64).reshape(11, 32, 32)
    h = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    local = [(int(h[i, i]), int(h[i, 16+i]),
              int(h[16+i, i]), int(h[16+i, 16+i])) for i in range(16)]
    numerator = transform(split, local)
    divisor = 1 << (jet["formal_degree"]//2)
    unit = {mask: value for mask,value in numerator.items() if value}
    assert unit and all(mask.bit_count() == 12 and -(1 << 63) <= value < (1 << 63)
                        for mask,value in unit.items())
    with UNIT.open("wb") as output:
        output.write(b"P06H8U01" + struct.pack("<I", len(unit)))
        for mask,value in sorted(unit.items()):
            output.write(struct.pack("<Iq", mask, value))
    prepared = fock.terms(sorted(unit.items()))
    right = right_q.right_charge_input(0)
    assert right == {32768: -1}
    after = defaultdict(int)
    for state,factor in right.items():
        for output,value in fock.source_action(state, prepared).items():
            after[output] += factor*value
    after = {state:value for state,value in after.items() if value}
    pbw = fock.load_pbw()
    inverse_pbw = {state:index for index,state in enumerate(pbw[0])}
    full = full_pbw(after, pbw, inverse_pbw)
    assert full
    charges = Counter(abs(fock.charge(state)) for state in full)
    result = {
        "schema": "p06-grade8-q6-theta20-40010-h1-input0-full-output-v1",
        "passed": True,
        "source_index": 28,
        "literal_input": 0,
        "right_q": {str(k):v for k,v in right.items()},
        "unit_numerator_support": len(unit),
        "unit_numerator_payload": str(UNIT.relative_to(ROOT)),
        "unit_numerator_payload_sha256": sha(UNIT),
        "unit_numerator_gcd": math.gcd(*unit.values()),
        "unit_denominator": divisor,
        "unit_numerator_max_abs": max(map(abs,unit.values())),
        "after_t_support": len(after),
        "full_output_support": len(full),
        "full_output_numerator_sha256": output_hash(full),
        "full_output_numerator_gcd": math.gcd(*full.values()),
        "full_output_denominator": divisor,
        "absolute_charge_histogram": {str(k):v for k,v in sorted(charges.items())},
        "largest_output_cells": [[state,value] for state,value in sorted(full.items(),key=lambda x:(-abs(x[1]),x[0]))[:32]],
        "lowest_output_cells": [[state,value] for state,value in sorted(full.items())[:32]],
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in (JET, split_path, GAMMA, fock.PBW)},
        "scope": "One-source input-zero all-charge full Fhat*T*right-Q target preflight. Unit and output numerators retain a common formal-degree denominator64 because individual unit cells are not all divisible. A nonzero row does not imply selector obstruction until same-row h0 ambient correction and source constraint are checked.",
    }
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),len(unit),len(full),result["largest_output_cells"][:5],flush=True)


if __name__ == "__main__":
    main()
