#!/usr/bin/env python3
"""Independent factorized-rotor and unfiltered PBW replay for grade-eight h1."""

from collections import Counter, defaultdict
import hashlib
import json
import math
from pathlib import Path
import struct

import numpy as np

import p06_grade24_h3_f1_probe as fock
from p06_grade10_selected8_h4_fulloutput_independent_v1 import factorized_unit_numerator, source


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
JET = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-filtered-jet-v1.json"
PRODUCER = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-input0-full-output-v1.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
OUT = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-input0-full-output-independent-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def record_hash(records):
    digest = hashlib.sha256()
    for state, coefficient in sorted(records.items()):
        digest.update(f"{state}:{coefficient}\n".encode())
    return digest.hexdigest()


def main():
    assert not OUT.exists()
    jet = json.loads(JET.read_text())
    producer = json.loads(PRODUCER.read_text())
    assert jet["passed"] and producer["passed"]
    split_path = ROOT / jet["split_payload"]
    assert sha(split_path) == jet["split_sha256"]
    split = source(split_path, b"P06H8J01")
    assert len(split) == jet["split_support"] == 204
    gamma = np.frombuffer(GAMMA.read_bytes(), dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    h = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    local = [(int(h[i, i]), int(h[i, 16 + i]),
              int(h[16 + i, i]), int(h[16 + i, 16 + i])) for i in range(16)]
    assert all(a * d - b * c == 2 for a, b, c, d in local)
    unit, group_count = factorized_unit_numerator(split, local)
    unit_path = ROOT / producer["unit_numerator_payload"]
    assert len(unit) == producer["unit_numerator_support"] == 171264
    assert math.gcd(*unit.values()) == producer["unit_numerator_gcd"]
    assert max(map(abs, unit.values())) == producer["unit_numerator_max_abs"]
    assert set(mask.bit_count() for mask in unit) == {12}
    encoded = b"P06H8U01" + struct.pack("<I", len(unit)) + b"".join(
        struct.pack("<Iq", mask, coefficient) for mask, coefficient in sorted(unit.items()))
    assert hashlib.sha256(encoded).hexdigest() == sha(unit_path) == producer["unit_numerator_payload_sha256"]
    # Direct Clifford action provides a separate signed-monomial calibration.
    direct_samples = {}
    for mask in (sorted(unit)[0], sorted(unit)[len(unit) // 2], sorted(unit)[-1]):
        direct_samples[str(mask)] = list(fock.direct_term_action(mask, 32768))
    prepared = fock.terms(unit.items())
    after = {state: -coefficient for state, coefficient in
             fock.source_action(32768, prepared).items()}
    assert len(after) == producer["after_t_support"]
    states, starts, sizes, offsets, matrix = fock.load_pbw()
    inverse = {state: i for i, state in enumerate(states)}
    full = defaultdict(int)
    for state, coefficient in after.items():
        index = inverse[state]
        for step in range(sizes[index]):
            target = starts[index] + step
            raw = matrix[offsets[index] + step]
            assert raw % 256 == 0
            factor = raw // 256 + (660 if target == index else 0)
            if factor:
                full[states[target]] += coefficient * factor
    full = {state: coefficient for state, coefficient in full.items() if coefficient}
    assert len(full) == producer["full_output_support"] == 36
    assert record_hash(full) == producer["full_output_numerator_sha256"]
    assert math.gcd(*full.values()) == producer["full_output_numerator_gcd"]
    assert all(coefficient % 64 == 0 for coefficient in full.values())
    assert [[state, full[state]] for state in sorted(full)[:32]] == producer["lowest_output_cells"]
    assert [[state, coefficient] for state, coefficient in
            sorted(full.items(), key=lambda x: (-abs(x[1]), x[0]))[:32]] == producer["largest_output_cells"]
    charges = Counter(abs(fock.charge(state)) for state in full)
    assert {str(k): v for k, v in sorted(charges.items())} == producer["absolute_charge_histogram"]
    result = {
        "schema": "p06-grade8-q6-theta20-40010-h1-input0-full-output-independent-v1",
        "passed": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (JET, PRODUCER, split_path, unit_path, GAMMA, fock.PBW)},
        "factorized_pair_groups": group_count,
        "unit_numerator_support": len(unit),
        "unit_numerator_payload_sha256": hashlib.sha256(encoded).hexdigest(),
        "unit_numerator_gcd": math.gcd(*unit.values()),
        "unit_denominator": 64,
        "direct_clifford_sample_actions": direct_samples,
        "after_t_support": len(after),
        "full_output_support": len(full),
        "full_output_numerator_sha256": record_hash(full),
        "full_output_numerator_gcd": math.gcd(*full.values()),
        "full_output_denominator": 64,
        "absolute_charge_histogram": {str(k): v for k, v in sorted(charges.items())},
        "scope": "Independent factorized split-to-unit rotor and all-charge input0 PBW target for one grade8 h1 source. Normalization is delayed until after Clifford/PBW action. Ambient h0 correction and selector compatibility are not tested.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT), len(unit), len(full), flush=True)


if __name__ == "__main__":
    main()
