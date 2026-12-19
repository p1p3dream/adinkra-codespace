#!/usr/bin/env python3
"""Finite regular-G4 grade slices and engineering-dimension caveat."""
from __future__ import annotations

import hashlib
import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
KOSZUL = P06 / "actual-image-curvature-fourform-koszul-finite-presentation.json"
TRIPLE = P06 / "actual-image-selector-three-factor-morita-character-audit.json"
OUT = P06 / "actual-image-curvature-fourform-engineering-grade-table.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    src = json.loads(KOSZUL.read_text())
    triple = json.loads(TRIPLE.read_text())
    assert src["passed"] and src["regular_G4_module_rank"] == 154
    assert triple["passed"] and triple["type768_in_reduced16_tensor_right84"] == 1
    primitive = src["regular_G4_primitive_by_theta_and_momentum"]
    primitive_grade = Counter()
    for row in primitive:
        primitive_grade[row["theta"] - 2 * row["momentum_degree"]] += row["multiplicity"]
    assert sorted(primitive_grade.items()) == [
        (-2, 5), (0, 12), (2, 16), (4, 18), (6, 18), (8, 18),
        (10, 18), (12, 16), (14, 12), (16, 7), (18, 4),
        (20, 3), (22, 2), (24, 2), (26, 2), (28, 1)]
    assert sum(value for grade, value in primitive_grade.items() if grade % 4 == 0) == 77
    assert sum(value for grade, value in primitive_grade.items() if grade % 4 == 2) == 77
    for grade in (-4, -6, -8, -10):
        powers = [(row["theta"] - 2 * row["momentum_degree"] - grade) // 4
                  for row in primitive
                  if row["theta"] - 2 * row["momentum_degree"] >= grade
                  and (row["theta"] - 2 * row["momentum_degree"] - grade) % 4 == 0]
        assert powers and min(powers) >= 1
    slices = []
    for grade in range(-2, 31, 2):
        eligible = [dict(row, s_power=(row["theta"] - 2 * row["momentum_degree"] - grade) // 4)
                    for row in primitive
                    if row["theta"] - 2 * row["momentum_degree"] >= grade
                    and (row["theta"] - 2 * row["momentum_degree"] - grade) % 4 == 0]
        count = sum(row["multiplicity"] for row in eligible)
        status = "uncomputed"
        if grade == 14: status = "eight of twenty strict regular sources calibrated: C rank3/kernel5 and constrained longitudinal image rank2 on this subfamily; full source and selector open"
        if grade == 16: status = "scoped homogeneous strict regular-G4 physical-null84 selector obstruction sealed with complete thirteen-source and ambient Morita corrections; no cross-grade claim"
        if grade in (18, 20, 22): status = "scoped strict regular-G4 homogeneous physical-null84 selector obstruction sealed with complete ambient Morita correction rows; no cross-grade or universal claim"
        if grade in (24, 26, 28): status = "strict regular-descending C_sigma source kernel zero"
        if grade == 30: status = "no regular-descending source channels"
        slices.append({"grade": grade, "regular_source_dimension": count,
                       "primitive_generator_count_at_grade": primitive_grade[grade],
                       "C_sigma_selector_status": status,
                       "eligible_primitive_terms": eligible})
    expected = {18: 8, 20: 6, 22: 4, 24: 3, 26: 2, 28: 1, 30: 0}
    assert {row["grade"]: row["regular_source_dimension"] for row in slices
            if row["grade"] in expected} == expected
    receipt = {
        "schema": "p06-fourform-engineering-grade-table-v1",
        "passed": True,
        "engineering_relation": "For scale-free local map, Δ_A4+q=Δ_U+n/2, so g=n−2q=2(Δ_A4−Δ_U).",
        "admissibility": "No scalar-superfield/four-form engineering dimension pair is pinned in the current construction. The table is a family of possible categories, not a claim that all grades are physically admissible or mixable.",
        "s_action": "Multiplication by s=p² lowers g by4. At a fixed g, each primitive generator appears with at most one nonnegative s power k=(g_primitive−g)/4.",
        "primitive_grade_counts": {str(k): v for k, v in sorted(primitive_grade.items())},
        "residue_class_primitive_ranks": {"g_mod4_0": 77, "g_mod4_2": 77},
        "finite_null_unit_window": "For strict regular-G4 maps with regular parameter jets, g>28 has no source. If g<-2, every source T in that grade is s*T0. The actual C_sigma is the kernel of polynomial M_sigma,N_old into a torsion-free DVR module, hence is s-saturated: T in C_sigma implies T0 in C_sigma. Thus Fhat(T)=s Fhat(T0) lies in s*I_C and has zero intrinsic null-fiber class. Only g=-2,0,...,28 can carry a nonzero physical-null unit in this strict category.",
        "finite_window_caveats": "This does not cover image-only descent modulo ker Fhat, nonregular parameter poles, dimensionful cross-grade couplings, compensators, or other parent sources. It is a necessary window, not existence at any listed grade.",
        "grade_slices": slices,
        "scope": "Exact finite strict regular-G4 source dimensions by engineering grade, with current C_sigma/selector status. Image-only Fhat descent, cross-grade dimensionful couplings, and parent extensions remain separate.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (KOSZUL, TRIPLE)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
