#!/usr/bin/env python3
"""Independent exact full36-output rank replay for grade-eight h1 N0 type768."""

from pathlib import Path
import hashlib
import itertools
import json
import struct

import numpy as np

import p06_grade24_h3_type768_physical_source as physical
from p06_grade8_h1_n0_type768_literal_independent_v1 import physical_records, exact_rank


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
RAW = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-input0-n0-raw-response-matrix-v2.json"
MODULE = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-n0-type768-target-weight-module-v2.json"
LOWER = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-n0-module-lowering-independent-v1.json"
LITERAL = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-n0-type768-literal-independent-v1.json"
PHASE = P06 / "actual-image-curvature-fourform-grade24-h3-type768-highest.json"
PRODUCER = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-n0-type768-input0-quotient-v2.json"
OUT = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-n0-type768-quotient-independent-v2.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    raw, module, lower, literal, phase_data, producer = [
        json.loads(path.read_text()) for path in
        (RAW, MODULE, LOWER, LITERAL, PHASE, PRODUCER)]
    assert all(x["passed"] for x in (raw, module, lower, literal, producer))
    assert lower["independent_full_module_dimension"] == 768
    assert lower["independent_target_weight_multiplicity"] == 12
    matrix_path = ROOT / raw["raw_response_matrix_payload"]
    assert sha(matrix_path) == raw["raw_response_matrix_sha256"]
    blob = matrix_path.read_bytes()
    assert blob[:8] == b"P06N0M02"
    count = struct.unpack_from("<I", blob, 8)[0]
    assert count == 2688 and len(blob) == 12 + count * (4 + 72 * 8)
    response = {}
    for k in range(count):
        values = struct.unpack_from("<HH" + "q" * 72, blob, 12 + k * (4 + 72 * 8))
        response[values[:2]] = values[2:]
    phases = phase_data["abstract_spinor_phase_from_physical"]
    join = np.frombuffer(physical.JOIN.read_bytes(), dtype="<i8", count=2048, offset=176).reshape(32, 32, 2)
    inverse = join[:, :, 0] + 1j * join[:, :, 1]
    triples = {triple: index for index, triple in enumerate(itertools.combinations(range(9), 3))}
    ambient = []
    nonzero_coordinates = []
    for sector in ("84x128", "128x84"):
        for state in module["target_weight_states"]:
            records = physical_records(state, sector, phases, inverse, triples)
            vector = [0] * 72
            for pair, (re, im) in records.items():
                column = response.get(pair)
                if column is None:
                    continue
                for j in range(36):
                    vector[j] += re * column[j] - im * column[36 + j]
                    vector[36 + j] += re * column[36 + j] + im * column[j]
            assert vector[raw["source_output_states"].index(36851)] == 0
            assert vector[36 + raw["source_output_states"].index(36851)] == 0
            nonzero_coordinates.append(sum(bool(value) for value in vector))
            ambient.append(vector)
            ambient.append([-value for value in vector[36:]] + vector[:36])
    assert len(ambient) == 48
    source = raw["source_output_normalized_values"] + [0] * 36
    assert source[raw["source_output_states"].index(36851)] == 925650
    ambient_rank = exact_rank(ambient)
    joint_rank = exact_rank(ambient + [source])
    assert (ambient_rank, joint_rank) == (18, 19)
    assert nonzero_coordinates == [x["response_nonzero_coordinates"] for x in producer["column_details"]]
    receipt = {
        "schema": "p06-grade8-q6-theta20-40010-h1-n0-type768-quotient-independent-v2",
        "passed": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (RAW, MODULE, LOWER, LITERAL, PHASE, PRODUCER, matrix_path,
                          physical.JOIN, physical.PHYS, physical.REPS)},
        "full_module_dimension_independently_lowered": 768,
        "relevant_contragredient_weight_dimension_per_sector": 12,
        "physical_complex_columns": 24,
        "physical_real_columns": 48,
        "ambient_exact_rank_on_72_real_coordinates": ambient_rank,
        "with_source_exact_rank": joint_rank,
        "clean_literal_input_output": [0, 36851],
        "clean_literal_source_response": 925650,
        "scope": "Complete target-weight type768 N0 ambient on the 36 full-PBW input0 source outputs. Exact rank18 to19 and a literal clean row establish one necessary h1 source coefficient condition. C_sigma compatibility is separately bound by the literal audit; other heights and parent classes remain open.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT), flush=True)


if __name__ == "__main__":
    main()
