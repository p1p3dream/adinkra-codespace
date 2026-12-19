#!/usr/bin/env python3
"""Bind the full rank-120 polynomial image operator to the archived unit Fock matrix."""

from __future__ import annotations

import hashlib
import json
from collections import Counter
from pathlib import Path

import p06_grade24_h3_f1_probe as fock

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_fhat_unit_filter_audit_v1.json"
FACTOR = ROOT / "results/scalar_120_mass_shell_factor_v1/sealed_report.json"
CHARGE_SIX = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-selector-charge6-fhat-projector-independent-audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def factors(q: int) -> tuple[int, int]:
    q2 = q * q
    e6 = q2
    for m in (1, 2, 3, 4, 5, 7, 8):
        e6 *= q2 - m * m
    h = q2
    for m in (2, 4, 8):
        h *= q2 - m * m
    return e6, h


def main() -> None:
    assert not OUT.exists()
    factor = json.loads(FACTOR.read_text())
    charge_six = json.loads(CHARGE_SIX.read_text())
    assert factor["passed"] and charge_six["passed"]
    assert factor["new_weighted_D_degree"] == 32
    assert charge_six["exact_rank_by_squarefree_polynomial_and_trace"] == 120
    states, starts, sizes, offsets, matrix = fock.load_pbw()
    assert len(states) == 65536 and len(matrix) == 3140062
    charges = [abs(fock.charge(state)) for state in states]
    by_charge = Counter()
    full_nonzero = Counter()
    unfiltered_off_six = 0
    checked = 0
    mutation_detected = False
    for row in range(len(states)):
        q = charges[row]
        e6, h = factors(q)
        first, size = starts[row], sizes[row]
        assert first <= row < first + size
        for j in range(size):
            column = first + j
            raw = matrix[offsets[row] + j]
            assert raw % 256 == 0
            a = raw // 256
            if a:
                assert charges[column] == q
            numerator = a + (660 if row == column else 0)
            actual = 660 * e6 * (row == column) - 135135 * h * a
            filtered = e6 * numerator
            assert actual == filtered
            if numerator and q != 6:
                unfiltered_off_six += 1
                if not mutation_detected:
                    assert actual == 0 and numerator != actual
                    mutation_detected = True
            if actual:
                full_nonzero[q] += 1
            by_charge[q] += 1
            checked += 1
    assert checked == 3140062 and mutation_detected
    assert dict(full_nonzero) == {6: 720}
    assert factors(6)[0] == 87178291200
    report = {
        "schema": "coupled-vector-320-fhat-unit-filter-audit-v1",
        "passed": True,
        "unit_momentum": "s=1",
        "operator": "Fhat120=660 E6-135135 H A=E6(A+660)",
        "complete_pbw_cells_checked": checked,
        "full_operator_nonzero_edges_by_absolute_charge": dict(full_nonzero),
        "unfiltered_numerator_nonzero_edges_outside_charge_six": unfiltered_off_six,
        "wrong_unfiltered_operator_mutation_detected": mutation_detected,
        "charge_six_E6": factors(6)[0],
        "certified_charge_six_rank": charge_six["exact_rank_by_squarefree_polynomial_and_trace"],
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (fock.PBW, FACTOR, CHARGE_SIX, Path(__file__))},
        "boundary": "Full unit-Fock normalization check, not a coupled T330/L330 convention join, an intrinsic null-DVR image, or an off-shell result.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "full_nonzero": dict(full_nonzero), "off_six_numerator": unfiltered_off_six}))


if __name__ == "__main__":
    main()
