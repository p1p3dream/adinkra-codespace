#!/usr/bin/env python3
"""Exact complete strict regular-G4 grade-six source Hom inventory."""

import hashlib
import itertools
import json
from collections import Counter
from pathlib import Path

from p06_psi_q2_hom_inventory import VECTOR, add, decompose, sym_weights, tensor
from p06_curvature_fourform_grade26_hom_independent import fixture

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
KOSZUL = BASE / "actual-image-curvature-fourform-koszul-finite-presentation.json"
KOSZUL_AUDIT = BASE / "actual-image-curvature-fourform-regular-koszul-rank-independent-audit.json"
STATUS = BASE / "actual-image-curvature-fourform-homogeneous-even-grade-status-v4.json"
OUT = BASE / "actual-image-curvature-fourform-grade6-regular-hom-inventory-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    koszul, audit, status = [json.loads(path.read_text())
                             for path in (KOSZUL, KOSZUL_AUDIT, STATUS)]
    assert all(item["passed"] for item in (koszul, audit, status))
    grade_status = next(item for item in status["grades"] if item["grade"] == 6)
    assert grade_status["complete_regular_descending_hom_dimension"] == 56
    primitive = Counter({
        (item["theta"], item["momentum_degree"]): item["multiplicity"]
        for item in koszul["regular_G4_primitive_by_theta_and_momentum"]
    })
    source = {}
    for exterior_degree in range(4):
        form = Counter(add(*(VECTOR[i] for i in subset))
                       for subset in itertools.combinations(range(11),
                                                           exterior_degree))
        source[exterior_degree] = {}
        for momentum_degree in range(9):
            harmonic = (sym_weights(momentum_degree) -
                        sym_weights(momentum_degree - 2)
                        if momentum_degree >= 2 else
                        sym_weights(momentum_degree))
            source[exterior_degree][momentum_degree] = decompose(
                tensor(harmonic, form))
    rows = []
    by_q = Counter()
    for q in range(1, 13):
        theta = 6 + 2 * q
        target = fixture(max(theta, 32 - theta))
        for s_power in range(q // 2 + 1):
            primitive_q = q - 2 * s_power
            if primitive_q > 8:
                continue
            multiplicities = Counter()
            for k, sign, m in ((3, 1, primitive_q - 1),
                               (2, -1, primitive_q - 2),
                               (1, 1, primitive_q - 3),
                               (0, -1, primitive_q - 4)):
                if m >= 0:
                    multiplicities.update({label: sign * count
                                           for label, count in
                                           source[k][m].items()})
            assert all(count >= 0 for count in multiplicities.values())
            row_total = 0
            for label, source_count in sorted(multiplicities.items()):
                target_count = target.get(label, 0)
                if not source_count or not target_count:
                    continue
                count = source_count * target_count
                rows.append({
                    "theta": theta,
                    "momentum_degree": q,
                    "s_power": s_power,
                    "primitive_momentum_degree": primitive_q,
                    "irrep": label,
                    "source_multiplicity": source_count,
                    "target_multiplicity": target_count,
                    "hom_multiplicity": count,
                })
                by_q[q] += count
                row_total += count
            assert row_total == primitive[(theta, primitive_q)], (
                theta, q, s_power, row_total,
                primitive[(theta, primitive_q)])
    assert sum(item["hom_multiplicity"] for item in rows) == 56
    assert sum(item["hom_multiplicity"] for item in rows
               if item["s_power"] == 0) == 18
    assert sum(item["hom_multiplicity"] for item in rows
               if item["s_power"] > 0) == 38
    observed = Counter()
    for item in rows:
        observed[str(item["theta"])] += item["hom_multiplicity"]
    assert dict(observed) == grade_status["theta_level_counts"]
    report = {
        "schema": "p06-grade6-regular-hom-inventory-v1",
        "passed": True,
        "complete_strict_regular_source_dimension": 56,
        "new_primitive_channel_count": 18,
        "s_dressed_higher_grade_channel_count": 38,
        "complete_irrep_rows": rows,
        "multiplicity_by_momentum_degree": {
            str(q): by_q[q] for q in range(1, 13)},
        "theta_level_counts": dict(observed),
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (KOSZUL, KOSZUL_AUDIT, STATUS,
                                      Path(__file__))},
        "scope": "Complete exact Spin11 regular-G4 homogeneous grade-six source Hom inventory and s-dressing counts. This only identifies representation channels. Explicit longitudinal source payloads, generic-nonnull C/Fhat ranks, filtered selector equations and image-only or mixed-grade constructions remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), len(rows), dict(by_q))


if __name__ == "__main__":
    main()
