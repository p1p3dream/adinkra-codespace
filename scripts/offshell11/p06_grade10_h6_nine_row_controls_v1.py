#!/usr/bin/env python3
"""Unrestricted W1/W3/W5 controls for nine source-guided h6 selector rows."""

import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.argv = [sys.argv[0], "1"]
import p06_grade10_h6_nine_row_ambient_rank_v1 as ambient
from p06_grade10_h12_h11_lower_controls_independent_v1 import direct, multiply
from p06_selector_n6_radial_wedge_independent_audit import wedge
from p06_selector_n1_128_live_total768_unit_rows import inverse_phys
from p06_selector_split_to_unit_fock_adapter import load_h, ROTOR
from p06_selector_split_to_unit_physical_adapter_audit import physical_basis
from vector_grade14_transverse_scalar_coordinate_charge_dual import read_join, JOIN
import p06_grade24_h3_f1_probe as fock

P06 = ROOT / "docs/11d-offshell-work/P06"
OUT = P06 / "actual-image-curvature-fourform-grade10-h6-nine-row-unrestricted-controls-v1.json"
WORDS = ((0,), (0, 1, 14), (0, 1, 6, 9, 14))
PAIRS = ((0, 52), (0, 128), (52, 128), (9, 194))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def control(word, left_index, right_index, inverse, join, rotor, reverse):
    total = [[Fraction(0), Fraction(0)] for _ in range(9)]
    contributors = 0
    for (active, radical), coefficient in inverse.items():
        right = join[right_index].get(active ^ 255)
        if right is None:
            continue
        parity = (-1 if (active & 0xaa).bit_count() & 1 else 1) * (
            -1 if active.bit_count() & 1 else 1)
        for radial_out, step in dict(ambient.wick(word, radical)).items():
            for left_active, left in join[left_index].items():
                image = physical_basis(left_active, radial_out, rotor)
                values = [sum(weight[k] * image.get(state, 0)
                              for state, weight in reverse[0].items()) for k in range(9)]
                if not any(values):
                    continue
                real, imag = multiply(right, left)
                factor = coefficient * parity * step
                for k in range(9):
                    total[k][0] += factor * values[k] * real
                    total[k][1] += factor * values[k] * imag
                contributors += 1
    return total, contributors


def main():
    assert not OUT.exists()
    rotor = load_h()
    inverse = inverse_phys(0, rotor)
    assert len(inverse) == 256
    _, join = read_join()
    radical_states = {radical for _, radical in inverse}
    results = []
    for word in WORDS:
        for radical in radical_states:
            actual = dict(ambient.wick(word, radical))
            assert actual == dict(wedge(word, radical)) == direct(word, radical)
        found = None
        for left_index, right_index in PAIRS:
            values, contributors = control(word, left_index, right_index, inverse, join,
                                            rotor, ambient.REVERSE)
            if contributors and any(any(pair) for pair in values):
                found = {
                    "radical_word": list(word),
                    "physical_left_right": [left_index, right_index],
                    "nine_literal_row_values": [[str(x) for x in pair] for pair in values],
                    "contributing_terms": contributors,
                    "one_record_doubling_delta": [[str(x) for x in pair] for pair in values],
                    "chevalley_wedge_direct_state_checks": len(radical_states),
                }
                break
        assert found is not None, word
        results.append(found)
        print(word, found["physical_left_right"], found["nine_literal_row_values"], flush=True)
    report = {
        "schema": "p06-grade10-h6-nine-row-unrestricted-controls-v1",
        "passed": True,
        "controls": results,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (JOIN, ROTOR, fock.PBW)},
        "scope": "Unrestricted physical W1/W3/W5 positive controls on nine h6 literal rows with direct Chevalley, independent wedge, factorial action and one-record doubling mutation. Outside raw type768 target-weight basis; no selector inference.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
