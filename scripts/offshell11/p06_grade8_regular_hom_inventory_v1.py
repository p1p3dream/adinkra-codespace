#!/usr/bin/env python3
"""Enumerate all 47 strict regular-G4 homogeneous grade-eight source channels."""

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
STATUS = BASE / "actual-image-curvature-fourform-homogeneous-even-grade-status-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade8-regular-hom-inventory-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    koszul = json.loads(KOSZUL.read_text())
    audit = json.loads(KOSZUL_AUDIT.read_text())
    status = json.loads(STATUS.read_text())
    assert koszul["passed"] and audit["passed"] and status["passed"]
    expected_primitive = Counter({(item["theta"], item["momentum_degree"]): item["multiplicity"]
                                  for item in koszul["regular_G4_primitive_by_theta_and_momentum"]})
    source = {}
    for k in range(4):
        form = Counter(add(*(VECTOR[i] for i in subset))
                       for subset in itertools.combinations(range(11), k))
        source[k] = {}
        for m in range(9):
            harmonic = sym_weights(m) - sym_weights(m - 2) if m >= 2 else sym_weights(m)
            source[k][m] = decompose(tensor(harmonic, form))
    rows = []
    by_q = Counter()
    by_source_origin = Counter()
    for q in range(1, 13):
        theta = 8 + 2 * q
        target = fixture(max(theta, 32 - theta))
        for s_power in range(q // 2 + 1):
            primitive = q - 2 * s_power
            if primitive > 8:
                continue
            multiplicities = Counter()
            for k, sign, m in ((3, 1, primitive - 1),
                               (2, -1, primitive - 2),
                               (1, 1, primitive - 3),
                               (0, -1, primitive - 4)):
                if m >= 0:
                    multiplicities.update({label: sign * count
                                           for label, count in source[k][m].items()})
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
                    "primitive_momentum_degree": primitive,
                    "irrep": label,
                    "source_multiplicity": source_count,
                    "target_multiplicity": target_count,
                    "hom_multiplicity": count,
                })
                row_total += count
                by_q[q] += count
            assert row_total == expected_primitive[(theta, primitive)], (theta, q, s_power, row_total)
            by_source_origin[(theta, primitive)] += row_total
    assert sum(row["hom_multiplicity"] for row in rows) == 47
    assert sum(row["hom_multiplicity"] for row in rows if row["s_power"] == 0) == 18
    assert sum(row["hom_multiplicity"] for row in rows if row["s_power"] > 0) == 29
    assert {str(q): by_q[q] for q in range(1, 13)}
    report = {
        "schema": "p06-grade8-regular-hom-inventory-v1",
        "passed": True,
        "complete_strict_regular_source_dimension": 47,
        "new_primitive_channel_count": 18,
        "s_dressed_higher_grade_channel_count": 29,
        "complete_irrep_rows": rows,
        "multiplicity_by_momentum_degree": {str(q): by_q[q] for q in range(1, 13)},
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in (KOSZUL, KOSZUL_AUDIT, STATUS)},
        "scope": "Complete abstract Spin11 regular-G4 Hom inventory at homogeneous grade eight, with exact s dressing and irrep multiplicities. No longitudinal source payloads, generic-nonnull C/Fhat ranks, null selector, or mixed-grade claim are certified here.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), len(rows))


if __name__ == "__main__":
    main()
