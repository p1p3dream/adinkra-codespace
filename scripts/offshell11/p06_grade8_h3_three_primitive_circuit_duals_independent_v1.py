#!/usr/bin/env python3
"""Independent two-rotor full-PBW duals for three primitive h3 circuits."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
from p06_grade14_h8_q1_dual_target_probe import allowed_masks
from p06_grade10_h12_full21_row0_2_dual_independent_v1 import formal_source, transform


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = BASE / "actual-image-curvature-fourform-grade8-full47-source-manifest-v1.json"
OUTPUTS = BASE / "actual-image-curvature-fourform-grade8-h3-full8-input0-outputs-v1.json"
CIRCUITS = BASE / "actual-image-curvature-fourform-grade8-h3-three-primitive-n0-circuits-v1.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
OUT = BASE / "actual-image-curvature-fourform-grade8-h3-three-primitive-circuit-duals-independent-v1.json"
INDICES = (17, 18, 19, 20, 21, 34, 35, 36)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    manifest, outputs, circuits = [json.loads(path.read_text())
                                   for path in (MANIFEST, OUTPUTS, CIRCUITS)]
    assert manifest["passed"] and outputs["passed"] and circuits["passed"]
    assert outputs["source_indices"] == list(INDICES)
    states, starts, sizes, offsets, matrix = fock.load_pbw()
    inverse = {state: i for i, state in enumerate(states)}
    for output in circuits["circuit_support_union"]:
        target = inverse[output]
        reverse = []
        for i, state in enumerate(states):
            j = target - starts[i]
            if not 0 <= j < sizes[i]:
                continue
            raw = matrix[offsets[i] + j]
            assert raw % 256 == 0
            factor = raw // 256 + (660 if i == target else 0)
            if factor:
                reverse.append((state, factor))
        assert reverse == [(output, 660)]
    blob = GAMMA.read_bytes()
    assert blob[:8] == b"SQPGATE1"
    gamma = np.frombuffer(blob, dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    c = gamma[0] @ (gamma[1] + gamma[6])
    local = []
    for matrix32 in (np.eye(32, dtype=np.int64) + c,
                     np.eye(32, dtype=np.int64) - c):
        local.append([(int(matrix32[i, i]), int(matrix32[16 + i, i]),
                       int(matrix32[i, 16 + i]), int(matrix32[16 + i, 16 + i]))
                      for i in range(16)])
    rows = []
    for circuit in circuits["circuits"]:
        terms = [(int(output), Fraction(coefficient)) for output, coefficient in circuit]
        duals = {}
        supports = {}
        for degree in (14, 10):
            unit = {}
            for output, coefficient in terms:
                for mask in allowed_masks(32768, output, degree):
                    factor, actual_output = fock.direct_term_action(mask, 32768)
                    if not factor:
                        continue
                    assert actual_output == output
                    unit[mask] = unit.get(mask, Fraction(0)) - 660 * coefficient * factor
            unit = {mask: value for mask, value in unit.items() if value}
            split = transform(unit, local[0], 3)
            formal = transform(split, local[1])
            duals[degree] = formal
            supports[str(degree)] = {"unit": len(unit), "split": len(split),
                                      "formal": len(formal)}
        source_values = []
        for index, produced in zip(INDICES, outputs["rows"]):
            assert produced["source_index"] == index
            item = manifest["entries"][index]
            degree = item["formal_degree"]
            source = formal_source(dict(item, theta_degree=item["theta"]))
            numerator = sum(value * duals[degree].get(mask, 0)
                            for mask, value in source.items())
            divisor = 1 << (degree // 2 + 1)
            value = numerator / divisor
            expected = sum(coefficient
                           * Fraction(dict(produced["full_output_numerator"]).get(output, 0),
                                      produced["denominator"])
                           for output, coefficient in terms)
            assert value == expected
            source_values.append(value)
        assert source_values[:5] == [Fraction(x) for x in
                                    circuits["primitive_source_responses"][2 + len(rows)]]
        rows.append({"circuit": circuit, "dual_supports": supports,
                     "source_values": [[index, str(value)]
                                       for index, value in zip(INDICES, source_values)]})
        print(len(rows), supports, flush=True)
    result = {
        "schema": "p06-grade8-h3-three-primitive-circuit-duals-independent-v1",
        "passed": True,
        "rows": rows,
        "PBW_reverse_diagonal": 660,
        "PBW_reverse_outputs_checked": circuits["circuit_support_union"],
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (MANIFEST, OUTPUTS, CIRCUITS, GAMMA,
                                      fock.PBW, Path(__file__))},
        "scope": "Independent two-rotor dual and direct monomial charge action for three N0-null primitive h3 circuits. N2 correction and C_sigma remain separate.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
