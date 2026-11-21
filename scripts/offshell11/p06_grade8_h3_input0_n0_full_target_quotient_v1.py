#!/usr/bin/env python3
"""Full input-zero h3 target quotient by the exact two-copy N0 type768 image."""

import hashlib
import itertools
import json
from fractions import Fraction
from pathlib import Path

import numpy as np

import p06_grade24_h3_type768_physical_source as physical
import p06_selector_n1_128_live_total768_unit_rows as inverse_api
import p06_selector_split_to_unit_fock_adapter as rotor_api
import vector_grade14_transverse_scalar_coordinate_charge_dual as join_api
from p06_grade8_h1_n0_type768_literal_independent_v1 import exact_rank, physical_records
from p06_grade8_h3_input0_n0_pivot_preflight_v1 import raw_row


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
MODULE = BASE / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-n0-type768-target-weight-module-v2.json"
OUTPUTS = BASE / "actual-image-curvature-fourform-grade8-h3-full8-input0-outputs-v1.json"
PHASE = BASE / "actual-image-curvature-fourform-grade24-h3-type768-highest.json"
OUT = BASE / "actual-image-curvature-fourform-grade8-h3-input0-n0-full-target-quotient-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    module, outputs, phase_data = [json.loads(p.read_text())
                                   for p in (MODULE, OUTPUTS, PHASE)]
    assert module["passed"] and outputs["passed"]
    states = sorted({state for row in outputs["rows"]
                     for state, value in row["full_output_numerator"] if value})
    assert len(states) == 271
    phase = phase_data["abstract_spinor_phase_from_physical"]
    joined = np.frombuffer(physical.JOIN.read_bytes(), dtype="<i8", count=2048,
                           offset=176).reshape(32, 32, 2)
    inverse = joined[:, :, 0] + 1j * joined[:, :, 1]
    triples = {t: i for i, t in enumerate(itertools.combinations(range(9), 3))}
    physical_columns = []
    for sector in ("84x128", "128x84"):
        for state in module["target_weight_states"]:
            physical_columns.append(physical_records(state, sector, phase,
                                                     inverse, triples))
    assert len(physical_columns) == 24
    rotor = rotor_api.load_h()
    input_inverse = inverse_api.inverse_phys(0, rotor)
    _, join = join_api.read_join()
    real = [[] for _ in physical_columns]
    imag = [[] for _ in physical_columns]
    raw_counts = []
    for k, output in enumerate(states):
        raw = raw_row(output, input_inverse, join, rotor)
        raw_counts.append(len(raw))
        for i, column in enumerate(physical_columns):
            x = y = Fraction(0)
            for pair, (re, im) in column.items():
                a, b = raw.get(pair, (0, 0))
                x += re * a - im * b
                y += re * b + im * a
            real[i].append(x)
            imag[i].append(y)
        if (k + 1) % 25 == 0:
            print(k + 1, len(states), flush=True)
    ambient = []
    for x, y in zip(real, imag):
        ambient.append(x + y)
        ambient.append([-v for v in y] + x)
    sources = []
    for row in outputs["rows"]:
        values = dict(row["full_output_numerator"])
        sources.append([Fraction(values.get(state, 0), row["denominator"])
                        for state in states] + [Fraction(0)] * len(states))
    assert len(ambient) == 48 and len(sources) == 8
    print("ranking", len(states), flush=True)
    ambient_rank = exact_rank(ambient)
    joint_rank = exact_rank(ambient + sources)
    result = {
        "schema": "p06-grade8-h3-input0-n0-full-target-quotient-v1",
        "passed": True,
        "literal_input": 0,
        "output_states": states,
        "output_count": len(states),
        "raw_nonzero_column_counts": raw_counts,
        "type768_complex_columns": 24,
        "type768_real_columns": 48,
        "N0_exact_rank": ambient_rank,
        "N0_plus_eight_source_exact_rank": joint_rank,
        "N0_zero_literal_outputs": [state for k, state in enumerate(states)
                                     if all(x[k] == x[len(states) + k] == 0
                                            for x in ambient)],
        "input_sha256": {str(p.relative_to(ROOT)): sha(p)
                         for p in (MODULE, OUTPUTS, PHASE, physical.JOIN,
                                   join_api.JOIN, Path(__file__))},
        "scope": "Exact N0-only quotient of all 271 input-zero h3 source outputs. N2 correction and C_sigma are not included, so no selector reduction follows from rank increase alone.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), ambient_rank, joint_rank, flush=True)


if __name__ == "__main__":
    main()
