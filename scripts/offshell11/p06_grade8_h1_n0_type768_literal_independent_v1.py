#!/usr/bin/env python3
"""Independent literal grade-eight h1/type768 separator with physical ABI checks."""

from collections import defaultdict
from fractions import Fraction
import hashlib
import itertools
import json
from pathlib import Path
import struct

import numpy as np

import p06_grade24_h3_type768_highest_gate as spin
import p06_grade24_h3_type768_physical_source as physical


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
MODULE = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-n0-type768-target-weight-module-v2.json"
QUOTIENT = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-n0-type768-input0-quotient-v2.json"
RAW = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-input0-n0-raw-response-matrix-v2.json"
SOURCE = P06 / "actual-image-selector-n0-total768-highest-physical-sources.json"
PHASE = P06 / "actual-image-curvature-fourform-grade24-h3-type768-highest.json"
RANK = P06 / "actual-image-curvature-fourform-grade8-full47-allcharge-remote-rank-v1.json"
TARGET = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-input0-full-output-independent-v1.json"
OUT = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-n0-type768-literal-independent-v1.json"
ROW_STATE = 36851


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def gaussian(value):
    assert value.real == int(value.real) and value.imag == int(value.imag)
    return int(value.real), int(value.imag)


def add_sparse_modular(source, echelon, prime):
    row = {key: value % prime for key, value in source.items() if value % prime}
    while row:
        lead = min(row)
        if lead not in echelon:
            inverse = pow(row[lead], -1, prime)
            echelon[lead] = {key: value * inverse % prime for key, value in row.items()}
            return True
        factor = row.pop(lead)
        for key, value in echelon[lead].items():
            if key == lead:
                continue
            updated = (row.get(key, 0) - factor * value) % prime
            if updated:
                row[key] = updated
            else:
                row.pop(key, None)
    return False


def exact_rank(rows):
    echelon = {}
    for values in rows:
        row = {i: Fraction(value) for i, value in enumerate(values) if value}
        while row:
            lead = min(row)
            if lead not in echelon:
                scale = row[lead]
                echelon[lead] = {i: value / scale for i, value in row.items()}
                break
            factor = row.pop(lead)
            for i, value in echelon[lead].items():
                if i == lead:
                    continue
                updated = row.get(i, 0) - factor * value
                if updated:
                    row[i] = updated
                else:
                    row.pop(i, None)
    return len(echelon)


def vector(index):
    label = spin.V[index]
    if label == 0:
        return ((8, -2),)
    slot = abs(label) - 1
    return ((2 * slot, -1), (2 * slot + 1, -1j if label > 0 else 1j))


def wedge(triple, indices):
    result = defaultdict(complex)
    for choices in itertools.product(*(vector(index) for index in triple)):
        axes = [axis for axis, _ in choices]
        if len(set(axes)) != 3:
            continue
        sign = -1 if sum(axes[i] > axes[j] for i in range(3) for j in range(i + 1, 3)) & 1 else 1
        coefficient = sign
        for _, value in choices:
            coefficient *= value
        result[44 + indices[tuple(sorted(axes))]] += coefficient
    return {key: value for key, value in result.items() if value}


def physical_records(state, sector, phases, inverse, indices):
    result = defaultdict(complex)
    for t0, t1, t2, v, a, coefficient in state:
        for form, form_factor in wedge((t0, t1, t2), indices).items():
            for vector_index, vector_factor in vector(v):
                if vector_index >= 8:
                    continue
                for alpha in range(16):
                    spin_factor = inverse[16 + alpha, a]
                    if spin_factor:
                        pair = ((form, 128 + 16 * vector_index + alpha)
                                if sector == "84x128" else
                                (128 + 16 * vector_index + alpha, form))
                        result[pair] += coefficient * phases[a] * form_factor * vector_factor * spin_factor
    return {key: gaussian(value) for key, value in result.items() if value}


def main():
    assert not OUT.exists()
    module, quotient, raw, source, phase_data, rank_data, target = [
        json.loads(path.read_text()) for path in
        (MODULE, QUOTIENT, RAW, SOURCE, PHASE, RANK, TARGET)]
    assert all(x["passed"] for x in (module, quotient, raw, source, rank_data, target))
    assert module["target_weight"] == [-1, -1, -1, 1]
    assert module["target_weight_multiplicity_per_sector"] == 12
    assert quotient["source_output_weight"] == [1, 1, 1, -1]
    states = module["target_weight_states"]
    assert len(states) == 12
    target_weight = tuple(module["target_weight"])
    echelon = {}
    for state in states:
        weights = {tuple(sum(spin.vw(x)[i] for x in triple) + spin.vw(v)[i] + spin.sw(a)[i]
                         for i in range(4))
                   for *triple, v, a, coefficient in state if coefficient}
        assert weights == {target_weight}
        sparse = {(tuple(record[:3]), record[3], record[4]): record[5]
                  for record in state}
        assert add_sparse_modular(sparse, echelon, 1000003)
    assert len(echelon) == 12
    phase = phase_data["abstract_spinor_phase_from_physical"]
    join = np.frombuffer(physical.JOIN.read_bytes(), dtype="<i8", count=2048, offset=176).reshape(32, 32, 2)
    inverse = join[:, :, 0] + 1j * join[:, :, 1]
    indices = {triple: index for index, triple in enumerate(itertools.combinations(range(9), 3))}
    highest = [[*triple, v, a, coefficient] for triple, v, a, coefficient
               in source["entries"][0]["highest_seed"]]
    for entry in source["entries"]:
        actual = physical_records(highest, entry["sector"], phase, inverse, indices)
        expected = {(l, r): (re, im) for l, r, re, im in entry["typed_free_records"]}
        assert actual == expected
    matrix_path = ROOT / raw["raw_response_matrix_payload"]
    assert sha(matrix_path) == raw["raw_response_matrix_sha256"]
    blob = matrix_path.read_bytes()
    assert blob[:8] == b"P06N0M02"
    count = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + count * (4 + 72 * 8)
    row_index = raw["source_output_states"].index(ROW_STATE)
    raw_row = {}
    raw_other = {}
    for k in range(count):
        pos = 12 + k * (4 + 72 * 8)
        l, r = struct.unpack_from("<HH", blob, pos)
        raw_row[l, r] = struct.unpack_from("<q", blob, pos + 4 + 8 * row_index)[0]
        raw_other[l, r] = struct.unpack_from("<q", blob, pos + 4 + 8 * (36 + row_index))[0]
    zero_checks = 0
    record_counts = []
    for sector in ("84x128", "128x84"):
        for state in states:
            records = physical_records(state, sector, phase, inverse, indices)
            real = imag = 0
            for pair, (re, im) in records.items():
                x, y = raw_row.get(pair, 0), raw_other.get(pair, 0)
                real += re * x - im * y
                imag += re * y + im * x
            assert (real, imag) == (0, 0)
            zero_checks += 2
            record_counts.append(len(records))
    assert zero_checks == 48
    assert raw_row[44, 162] or raw_other[44, 162]
    source_numerator = 59241600
    assert raw["source_output_normalized_values"][row_index] == source_numerator // 64 == 925650
    for sign in ("plus", "minus"):
        crows = [entry["row"] for entry in rank_data["branches"][sign]["C_witnesses"]]
        assert len(crows) == 3 and all(len(row) == 47 for row in crows)
        unit = [0] * 47
        unit[28] = 1
        assert exact_rank(crows) == 3
        assert exact_rank(crows + [unit]) == 4
    receipt = {
        "schema": "p06-grade8-q6-theta20-40010-h1-n0-type768-literal-independent-v1",
        "passed": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (MODULE, QUOTIENT, RAW, matrix_path, SOURCE, PHASE, RANK, TARGET,
                          physical.JOIN, physical.PHYS, physical.REPS)},
        "contragredient_abstract_weight": list(target_weight),
        "target_weight_states_linearly_independent_mod_1000003": 12,
        "highest_physical_records_equal_both_sectors": True,
        "literal_input": 0,
        "literal_output": ROW_STATE,
        "raw_physical_column_44_162_nonzero": [raw_row[44, 162], raw_other[44, 162]],
        "type768_complex_columns_checked": 24,
        "type768_real_imag_zero_checks": zero_checks,
        "physical_record_counts": record_counts,
        "source_numerator": source_numerator,
        "source_denominator": 64,
        "source_normalized_value": 925650,
        "C_witness_rank": 3,
        "C_plus_source_index28_coordinate_rank": 4,
        "scope": "Independent 12-vector contragredient weight, physical highest calibration and all 24 type768 literal-row zero checks. Exact C witness span excludes source index28. Full module completeness is bound to producer lowering and the independent N0 character receipt; no other parent class or later height is addressed.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT), flush=True)


if __name__ == "__main__":
    main()
