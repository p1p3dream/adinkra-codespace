#!/usr/bin/env python3
"""Exact N0 type768 responses on eight raw h3 pivot outputs, before N2."""

import hashlib
import itertools
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

import p06_grade24_h3_type768_physical_source as physical
import p06_selector_n1_128_live_total768_unit_rows as inverse_api
import p06_selector_split_to_unit_fock_adapter as rotor_api
import p06_selector_split_to_unit_physical_adapter_audit as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as join_api
from p06_grade8_h1_n0_type768_literal_independent_v1 import exact_rank, physical_records


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
MODULE = BASE / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-n0-type768-target-weight-module-v2.json"
OUTPUTS = BASE / "actual-image-curvature-fourform-grade8-h3-full8-input0-outputs-v1.json"
PHASE = BASE / "actual-image-curvature-fourform-grade24-h3-type768-highest.json"
OUT = BASE / "actual-image-curvature-fourform-grade8-h3-input0-n0-pivot-preflight-v1.json"
STATES = (296, 872, 920, 1976, 2018, 4082, 5738, 6122)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def raw_row(output, input_inverse, join, rotor):
    output_basis = {label: 660 * value for label in rotor_api.candidate_split_labels(output)
                    if (value := adapter.physical_basis(*label, rotor).get(output, 0))}
    left_by_radical = defaultdict(dict)
    for (active, radical), value in output_basis.items():
        for left in range(44, 256):
            z = join[left].get(active)
            if not z:
                continue
            old = left_by_radical[radical].get(left, (0, 0))
            left_by_radical[radical][left] = (old[0] + value * z[0],
                                              old[1] + value * z[1])
    result = {}
    for (active, radical), weight in input_inverse.items():
        for left, L in left_by_radical.get(radical, {}).items():
            for right in range(44, 256):
                if not ((44 <= left < 128 <= right < 256) or
                        (44 <= right < 128 <= left < 256)):
                    continue
                R = join[right].get(active ^ 255)
                if not R:
                    continue
                sign = -1 if (active & 0xaa).bit_count() & 1 else 1
                re = L[0] * R[0] - L[1] * R[1]
                im = L[0] * R[1] + L[1] * R[0]
                old = result.get((left, right), (Fraction(0), Fraction(0)))
                result[left, right] = (old[0] + weight * sign * re,
                                       old[1] + weight * sign * im)
    return {key: value for key, value in result.items() if value != (0, 0)}


def main():
    assert not OUT.exists()
    module, outputs, phase_data = [json.loads(p.read_text())
                                   for p in (MODULE, OUTPUTS, PHASE)]
    assert module["passed"] and outputs["passed"]
    assert module["target_weight"] == [-1, -1, -1, 1]
    phase = phase_data["abstract_spinor_phase_from_physical"]
    joined = np.frombuffer(physical.JOIN.read_bytes(), dtype="<i8", count=2048,
                           offset=176).reshape(32, 32, 2)
    spin_inverse = joined[:, :, 0] + 1j * joined[:, :, 1]
    triples = {t: i for i, t in enumerate(itertools.combinations(range(9), 3))}
    physical_columns = []
    for sector in ("84x128", "128x84"):
        for state in module["target_weight_states"]:
            physical_columns.append(physical_records(state, sector, phase,
                                                     spin_inverse, triples))
    assert len(physical_columns) == 24
    rotor = rotor_api.load_h()
    input_inverse = inverse_api.inverse_phys(0, rotor)
    assert len(input_inverse) == 256
    _, join = join_api.read_join()
    raw_rows = []
    for output in STATES:
        raw_rows.append(raw_row(output, input_inverse, join, rotor))
        print(output, len(raw_rows[-1]), flush=True)
    ambient = []
    for column in physical_columns:
        vector = [Fraction(0)] * 16
        for i, raw in enumerate(raw_rows):
            for pair, (re, im) in column.items():
                x, y = raw.get(pair, (0, 0))
                vector[i] += re * x - im * y
                vector[8 + i] += re * y + im * x
        ambient.append(vector)
        ambient.append([-vector[8 + i] for i in range(8)] + vector[:8])
    sources = []
    for source in outputs["rows"]:
        response = dict(source["full_output_numerator"])
        sources.append([Fraction(response.get(output, 0), source["denominator"])
                        for output in STATES] + [Fraction(0)] * 8)
    assert len(ambient) == 48 and len(sources) == 8
    rank_ambient = exact_rank(ambient)
    rank_joint = exact_rank(ambient + sources)
    result = {
        "schema": "p06-grade8-h3-input0-n0-pivot-preflight-v1",
        "passed": True,
        "literal_input": 0,
        "output_states": list(STATES),
        "raw_nonzero_column_counts": [len(row) for row in raw_rows],
        "type768_complex_columns": 24,
        "type768_real_columns": 48,
        "N0_exact_rank_on_sixteen_real_outputs": rank_ambient,
        "N0_plus_eight_source_exact_rank": rank_joint,
        "N0_zero_literal_outputs": [state for i, state in enumerate(STATES)
                                     if all(v[i] == v[8 + i] == 0 for v in ambient)],
        "input_sha256": {str(p.relative_to(ROOT)): sha(p)
                         for p in (MODULE, OUTPUTS, PHASE, physical.JOIN,
                                   join_api.JOIN, Path(__file__))},
        "scope": "Exact N0 type768 rank preflight on eight raw h3 pivot outputs. N2 correction and C_sigma quotient are not included; this is not a selector reduction.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), rank_ambient, rank_joint, flush=True)


if __name__ == "__main__":
    main()
