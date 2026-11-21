#!/usr/bin/env python3
"""Exact first grade-eight h3 selector row, including N2+sN0 correction."""

import hashlib
import itertools
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

import p06_grade24_h3_type768_highest_gate as spin
import p06_grade24_h3_type768_physical_source as physical
import p06_selector_n1_128_live_total768_unit_rows as inverse_api
import p06_selector_split_to_unit_fock_adapter as rotor_api
import p06_selector_split_to_unit_physical_adapter_audit as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as join_api
from p06_grade8_h1_n0_type768_literal_independent_v1 import exact_rank, physical_records


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
MODULE = BASE / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-n0-type768-target-weight-module-v2.json"
H1 = BASE / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-first-necessary-binder-independent-v1.json"
DUAL = BASE / "actual-image-curvature-fourform-grade8-h3-row0-10646-dual-independent-v1.json"
N2 = BASE / "actual-image-curvature-fourform-grade8-h3-row0-10646-n2-independent-v1.json"
RANK = BASE / "actual-image-curvature-fourform-grade8-full47-allcharge-remote-rank-v1.json"
PHASE = BASE / "actual-image-curvature-fourform-grade24-h3-type768-highest.json"
OUT = BASE / "actual-image-curvature-fourform-grade8-h3-row0-10646-first-necessary-independent-v2.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    module, h1, dual, n2, rank_data, phase_data = [json.loads(p.read_text())
                                                    for p in (MODULE, H1, DUAL, N2, RANK, PHASE)]
    assert all(x["passed"] for x in (module, h1, dual, n2, rank_data))
    assert module["dimension_per_sector"] == 768
    assert module["target_weight"] == [-1, -1, -1, 1]
    assert module["target_weight_multiplicity_per_sector"] == 12
    assert dual["input"] == 0 and dual["output"] == 10646
    assert len(n2["entries"]) == 4
    assert all(x["all_rows_zero"] for x in n2["entries"])
    assert [x["raw_target_weight_columns"] for x in n2["entries"]] == [836, 1733, 836, 1733]
    output_weight = tuple(sum(spin.sw(i)[j] for i in range(16) if (10646 >> i) & 1)
                          for j in range(4))
    assert output_weight == (1, 1, 1, -1)
    assert tuple(-x for x in output_weight) == tuple(module["target_weight"])
    phase = phase_data["abstract_spinor_phase_from_physical"]
    joined = np.frombuffer(physical.JOIN.read_bytes(), dtype="<i8", count=2048,
                           offset=176).reshape(32, 32, 2)
    spin_inverse = joined[:, :, 0] + 1j * joined[:, :, 1]
    triples = {t: i for i, t in enumerate(itertools.combinations(range(9), 3))}
    rotor = rotor_api.load_h()
    input_inverse = inverse_api.inverse_phys(0, rotor)
    assert len(input_inverse) == 256
    _, join = join_api.read_join()
    output_basis = {label: 660 * value for label in rotor_api.candidate_split_labels(10646)
                    if (value := adapter.physical_basis(*label, rotor).get(10646, 0))}
    left_by_radical = defaultdict(dict)
    for (active, radical), value in output_basis.items():
        for left in range(44, 256):
            z = join[left].get(active)
            if not z:
                continue
            old = left_by_radical[radical].get(left, (0, 0))
            left_by_radical[radical][left] = (old[0] + value * z[0],
                                              old[1] + value * z[1])
    raw_columns = {}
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
                real = L[0] * R[0] - L[1] * R[1]
                imag = L[0] * R[1] + L[1] * R[0]
                old = raw_columns.get((left, right), (Fraction(0), Fraction(0)))
                raw_columns[left, right] = (old[0] + weight * sign * real,
                                            old[1] + weight * sign * imag)
    raw_columns = {key: value for key, value in raw_columns.items()
                   if value != (0, 0)}
    assert len(raw_columns) == 1344
    positive_pair = next(iter(raw_columns))
    zero_checks = 0
    record_counts = []
    mutation_canary = None
    for sector in ("84x128", "128x84"):
        for state_index, state in enumerate(module["target_weight_states"]):
            records = physical_records(state, sector, phase, spin_inverse, triples)
            real = imag = Fraction(0)
            for pair, (re, im) in records.items():
                x, y = raw_columns.get(pair, (0, 0))
                real += re * x - im * y
                imag += re * y + im * x
                if mutation_canary is None and (re * x - im * y or re * y + im * x):
                    mutation_canary = {"sector": sector, "state_index": state_index,
                                       "physical_pair": list(pair),
                                       "one_record_delta": [str(re * x - im * y),
                                                            str(re * y + im * x)]}
            assert real == imag == 0
            zero_checks += 2
            record_counts.append(len(records))
    assert zero_checks == 48
    assert mutation_canary is not None
    source_row = [Fraction(0)] * 47
    for item in dual["values"]:
        source_row[item["source_index"]] = Fraction(item["value"])
    assert source_row[17:22] == [-261360000, 11088000, 327888000, 90882000, 272646000]
    ranks = {}
    for branch in ("plus", "minus"):
        C = [entry["row"] for entry in rank_data["branches"][branch]["C_witnesses"]]
        h1_row = [0] * 47
        h1_row[28] = 1
        ranks[branch] = [exact_rank(C), exact_rank(C + [h1_row]),
                         exact_rank(C + [h1_row, source_row])]
        assert ranks[branch] == [3, 4, 5]
    result = {
        "schema": "p06-grade8-h3-row0-10646-first-necessary-independent-v2",
        "passed": True,
        "literal_row": [0, 10646],
        "source_values": [[i, str(v)] for i, v in enumerate(source_row) if v],
        "source_output_weight": list(output_weight),
        "N2_complete_raw_target_weight_columns": sum(x["raw_target_weight_columns"] for x in n2["entries"]),
        "N0_raw_physical_nonzero_columns": len(raw_columns),
        "N0_unrestricted_positive_pair": list(positive_pair),
        "N0_unrestricted_positive_value": [str(x) for x in raw_columns[positive_pair]],
        "N0_type768_complex_columns_checked": 24,
        "N0_type768_real_imag_zero_checks": zero_checks,
        "N0_physical_record_counts": record_counts,
        "N0_one_record_mutation_canary": mutation_canary,
        "C_h1_h3_rank_by_branch": ranks,
        "selected_necessary_source_dimensions": [44, 43, 42],
        "input_sha256": {str(p.relative_to(ROOT)): sha(p)
                         for p in (MODULE, H1, DUAL, N2, RANK, PHASE,
                                   physical.JOIN, join_api.JOIN, Path(__file__))},
        "scope": "One exact correction-clean h3 row on all eight first-height source channels, with complete N2 raw target-weight zero and complete relevant N0 type768 zero. It cuts the constrained grade-eight family 43 to 42 after the h1 gate in isolation; joint rows require a separate binder. Later h3 rows/heights and full selector remain open.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), ranks, flush=True)


if __name__ == "__main__":
    main()
