#!/usr/bin/env python3
"""Independent relevant type-768 N0 replay on h5 outputs 386 and 32771."""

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
from p06_grade8_h1_n0_type768_literal_independent_v1 import physical_records


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
MODULE = BASE / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-n0-type768-target-weight-module-v2.json"
PHASE = BASE / "actual-image-curvature-fourform-grade24-h3-type768-highest.json"
OUT = BASE / "actual-image-curvature-fourform-grade8-h5-two-additional-n0-independent-v1.json"
OUTPUTS = (386, 32771)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    module, phase_data = [json.loads(path.read_text()) for path in (MODULE, PHASE)]
    assert module["passed"] and module["dimension_per_sector"] == 768
    assert module["target_weight"] == [-1, -1, -1, 1]
    phase = phase_data["abstract_spinor_phase_from_physical"]
    joined = np.frombuffer(physical.JOIN.read_bytes(), dtype="<i8", count=2048,
                           offset=176).reshape(32, 32, 2)
    spin_inverse = joined[:, :, 0] + 1j * joined[:, :, 1]
    triples = {t: i for i, t in enumerate(itertools.combinations(range(9), 3))}
    rotor = rotor_api.load_h()
    input_inverse = inverse_api.inverse_phys(0, rotor)
    _, join = join_api.read_join()
    rows = []
    for output in OUTPUTS:
        weight = tuple(sum(spin.sw(i)[j] for i in range(16) if (output >> i) & 1)
                       for j in range(4))
        assert weight == (1, 1, 1, -1)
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
        raw_columns = {}
        for (active, radical), input_weight in input_inverse.items():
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
                    raw_columns[left, right] = (old[0] + input_weight * sign * real,
                                                old[1] + input_weight * sign * imag)
        raw_columns = {key: value for key, value in raw_columns.items()
                       if value != (0, 0)}
        assert raw_columns
        mutation = None
        checks = 0
        for sector in ("84x128", "128x84"):
            for state in module["target_weight_states"]:
                records = physical_records(state, sector, phase, spin_inverse, triples)
                real = imag = Fraction(0)
                for pair, (re, im) in records.items():
                    x, y = raw_columns.get(pair, (0, 0))
                    real += re * x - im * y
                    imag += re * y + im * x
                    if mutation is None and (re * x - im * y or re * y + im * x):
                        mutation = [str(re * x - im * y), str(re * y + im * x)]
                assert real == imag == 0
                checks += 2
        assert checks == 48 and mutation is not None
        rows.append({"literal_row": [0, output],
                     "N0_raw_physical_nonzero_columns": len(raw_columns),
                     "N0_type768_complex_columns_checked": 24,
                     "N0_type768_real_imag_zero_checks": checks,
                     "one_record_mutation_delta": mutation})
    result = {
        "schema": "p06-grade8-h5-two-additional-n0-independent-v1",
        "passed": True,
        "rows": rows,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (MODULE, PHASE, physical.JOIN,
                                      join_api.JOIN, Path(__file__))},
        "scope": "Independent exact complete relevant two-copy type-768 N0 row replay for h5 literal outputs 386 and 32771. N4 and N2 remain separate.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), rows)


if __name__ == "__main__":
    main()
