#!/usr/bin/env python3
"""Independent right C_F J^-1 contraction for the live physical44 N1 source."""
from __future__ import annotations

import hashlib
import itertools
import json
import struct
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

import p06_selector_split_to_unit_fock_adapter as bridge
import p06_selector_split_to_unit_physical_adapter_audit as physical_adapter
import p06_grade24_h3_f1_probe as pbw_api
import p06_grade24_h3_right_q_type768_probe as fhat_api
import vector_grade14_transverse_scalar_coordinate_charge_dual as split

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
HIGHEST = BASE / "actual-image-selector-n1-44-right84-total768-highest.json"
PRODUCER = BASE / "actual-image-selector-n1-44-total768-physical-frame.json"
PHASE = BASE / "actual-image-curvature-fourform-grade24-h3-type768-highest.json"
REPS = ROOT / "results/physical_null_graviton_arrow_v1/device_report.json.bin"
OUT = BASE / "actual-image-selector-n1-44-total768-right-covector-independent-audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def vector_numerators(index: int):
    labels = (1, 2, 3, 4, 0, -4, -3, -2, -1)
    value = labels[index]
    if value == 0:
        return [(8, -2)]
    slot = abs(value) - 1
    return [(2 * slot, -1), (2 * slot + 1, -1j if value > 0 else 1j)]


def multiply(x: tuple[int, int], y: tuple[int, int]) -> tuple[int, int]:
    return x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0]


def main() -> None:
    highest = json.loads(HIGHEST.read_text())
    producer = json.loads(PRODUCER.read_text())
    assert highest["passed"] and producer["passed"]
    phases = json.loads(PHASE.read_text())["abstract_spinor_phase_from_physical"]
    first, second = highest["highest_seeds"]
    combined = defaultdict(int)
    for factor, seed in ((1, first), (-3, second)):
        for entry in seed:
            key = (tuple(entry["metric_pair"]), entry["radical_spinor"],
                   tuple(entry["right_threeform"]))
            combined[key] += factor * entry["coefficient"]
    triples = {triple: i for i, triple in enumerate(itertools.combinations(range(9), 3))}
    records = defaultdict(complex)
    for (pair, spinor, right), coefficient in combined.items():
        if not coefficient:
            continue
        for j, left_factor in vector_numerators(pair[0]):
            for k, right_factor in vector_numerators(pair[1]):
                for entries in itertools.product(*(vector_numerators(v) for v in right)):
                    axes = [entry[0] for entry in entries]
                    if len(set(axes)) != 3:
                        continue
                    inversions = sum(axes[i] > axes[l] for i in range(3)
                                     for l in range(i + 1, 3))
                    value = coefficient * phases[spinor] * left_factor * right_factor
                    value *= -1 if inversions & 1 else 1
                    for _, factor in entries:
                        value *= factor
                    physical_right = 44 + triples[tuple(sorted(axes))]
                    if j <= k:
                        records[(j, k, spinor, physical_right)] += value
                    if k <= j:
                        records[(k, j, spinor, physical_right)] += value
    records = {key: (int(value.real), int(value.imag))
               for key, value in records.items() if value}
    assert len(records) == producer["left576_typed_record_count"] == 900
    reps = np.array(struct.unpack_from("<149248i", REPS.read_bytes(), 2120),
                    dtype=np.int64).reshape(583, 256)
    full_pairs = list(itertools.combinations_with_replacement(range(11), 2))
    free_pairs = list(itertools.combinations_with_replacement(range(9), 2))[:-1]
    pair_index = {}
    for j, k in free_pairs:
        row = reps[full_pairs.index((j + 2, k + 2)), :44]
        nonzero = np.nonzero(row)[0]
        assert len(nonzero) == 1 and row[nonzero[0]] == 1
        pair_index[j, k] = int(nonzero[0])
    assert set(pair_index.values()) == set(range(44))
    _, inverse = split.read_join()
    h = bridge.load_h()
    def inverse_phys(state):
        return {(a, r): (-value if (a.bit_count() * r.bit_count()) & 1 else value)
                for (a, r), value in bridge.inverse_unit_state(state, h).items()}
    input_inverse = inverse_phys(54817)
    active_support = {active for active, _ in input_inverse}
    right_physical = {right for _, _, _, right in records}
    right_bra_support = {active for right in right_physical
                         for active in range(256) if (active ^ 255) in inverse[right]}
    assert len(active_support & right_bra_support) == 11

    def contract(split_input):
        output = defaultdict(lambda: (Fraction(0), Fraction(0)))
        for (active_input, radial_input), scalar in split_input.items():
            for (j, k, spinor, right), value in records.items():
                right_coeff = inverse[right].get(active_input ^ 255)
                if right_coeff is None:
                    continue
                step, radial_output = split.prime_act(spinor, radial_input)
                if not step or (j, k) not in pair_index:
                    continue
                charge_sign = -1 if (active_input & 0xaa).bit_count() & 1 else 1
                left_index = pair_index[j, k]
                right_value = tuple(charge_sign * x for x in right_coeff)
                for active_output, left_coeff in inverse[left_index].items():
                    product = multiply(multiply(value, right_value), left_coeff)
                    key = (active_output, radial_output)
                    old = output[key]
                    output[key] = (old[0] + scalar * step * product[0],
                                   old[1] + scalar * step * product[1])
        return {key: value for key, value in output.items() if value != (0, 0)}

    pbw = pbw_api.load_pbw()
    inverse_pbw = {state: i for i, state in enumerate(pbw[0])}
    selected = []
    for state in (54817, 27031, 5737, 5992):
        ket = contract(inverse_phys(state))
        unit = defaultdict(lambda: (Fraction(0), Fraction(0)))
        for (active, radical), value in ket.items():
            for unit_state, coefficient in physical_adapter.physical_basis(active, radical, h).items():
                prior = unit[unit_state]
                unit[unit_state] = (prior[0] + coefficient * value[0],
                                    prior[1] + coefficient * value[1])
        unit = {key: value for key, value in unit.items() if value != (0, 0)}
        rows = []
        for part in (0, 1):
            denominators = [value[part].denominator for value in unit.values() if value[part]]
            scale = 1
            for denominator in denominators:
                scale = int(np.lcm(scale, denominator))
            vector = {key: int(value[part] * scale) for key, value in unit.items() if value[part]}
            image = fhat_api.left_f_after_t(vector, pbw, inverse_pbw)[0] if vector else {}
            rows.append([len(image), image.get(26898, 0)])
        selected.append([state, len(ket), len(unit), rows])
    assert selected == [[54817, 0, 0, [[0, 0], [0, 0]]],
                        [27031, 53, 188, [[0, 0], [0, 0]]],
                        [5737, 53, 188, [[0, 0], [0, 0]]],
                        [5992, 14, 44, [[0, 0], [0, 0]]]]
    control = contract({(3, 127): Fraction(1)})
    assert len(control) == 1
    receipt = {
        "schema": "p06-selector-n1-44-total768-right-covector-independent-audit-v1",
        "passed": True,
        "producer_sha256": sha(PRODUCER),
        "right_covector_formula": "y[u]=(-1)^popcount(u&0xaa) (J^-1 h)[u xor255] = (C_F J^-1 h)[u]; no conjugation or physical Gram",
        "typed_source_records_rebuilt": len(records),
        "right_physical_support": len(right_physical),
        "unit_input54817_inverse_split_support": len(input_inverse),
        "right_bra_and_input_active_overlap": len(active_support & right_bra_support),
        "selected_unit_columns": selected,
        "nonzero_control_split_ket_support": len(control),
        "scope": "Independent exact right-covector, native U_phys transport and Fhat replay for four selected unit columns of the single physical44 N1 total768 highest source. No other N1 sector or selector theorem is covered.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (HIGHEST, PRODUCER, PHASE, REPS, split.JOIN,
                                      BASE / "actual-image-selector-split-to-unit-physical-adapter-audit.json")},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
