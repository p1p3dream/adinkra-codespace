#!/usr/bin/env python3
"""Exact first gate for new local four-form parameter maps at grade 20."""

from __future__ import annotations

import hashlib
import itertools
import json
from collections import Counter
from pathlib import Path

import numpy as np

from p06_psi_q2_hom_inventory import SOURCE, VECTOR, add, decompose, dimension, sym_weights, tensor
from p06_curvature_fourform_grade26_hom_independent import fixture
from p06_curvature_fourform_grade24_selector_weight_preflight import form_source
from p06_curvature_fourform_grade24_null84_independent_audit import GAMMA, sign, wedge_l


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade20-parameter-inventory.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def wedge(mask, bit):
    if mask >> bit & 1:
        return 0, mask
    return (-1 if (mask >> (bit + 1)).bit_count() & 1 else 1), mask | (1 << bit)


def interior_p(mask):
    """p=v1, g(p,w1)=1/2, basis order v1..v5,z,w5..w1."""
    w1 = 10
    if not mask >> w1 & 1:
        return {}
    sign_interior = -1 if (mask & ((1 << w1) - 1)).bit_count() & 1 else 1
    return {mask ^ (1 << w1): sign_interior}


def old_p_g_twice(mask):
    """Twice P_G=2 epsilon_p iota_p, avoiding fractions."""
    out = {}
    for interior_mask, coefficient in interior_p(mask).items():
        exterior_sign, result = wedge(interior_mask, 0)
        if exterior_sign:
            out[result] = out.get(result, 0) + exterior_sign * coefficient
    return {key: value for key, value in out.items() if value}


def hom_inventory(grade, fourform):
    rows = []
    for q in range((32 - grade) // 2 + 1):
        theta = grade + 2 * q
        source = decompose(tensor(sym_weights(q), fourform))
        assert sum(dimension(label) * mult for label, mult in source.items()) == sum(sym_weights(q).values()) * 330
        target = fixture(theta)
        common = {label: source[label] * target[label] for label in source.keys() & target.keys()}
        rows.append({"momentum_degree": q, "theta_level": theta,
                     "channels": dict(sorted(common.items())),
                     "hom_dimension": sum(common.values())})
    return rows


def main():
    fourform = Counter(add(*(VECTOR[i] for i in ids))
                       for ids in itertools.combinations(range(11), 4))
    assert sum(fourform.values()) == 330
    assert decompose(fourform) == {"00010": 1}
    inventories = {str(grade): hom_inventory(grade, fourform)
                   for grade in (20, 22, 24)}
    assert [sum(x["hom_dimension"] for x in inventories[str(grade)])
            for grade in (20, 22, 24)] == [13, 9, 6]
    assert inventories["20"] == [
        {"momentum_degree": 0, "theta_level": 20, "channels": {"00010": 1}, "hom_dimension": 1},
        {"momentum_degree": 1, "theta_level": 22, "channels": {"00100": 1}, "hom_dimension": 1},
        {"momentum_degree": 2, "theta_level": 24, "channels": {"00010": 2, "10002": 1, "20010": 2}, "hom_dimension": 5},
        {"momentum_degree": 3, "theta_level": 26, "channels": {"00100": 1, "20100": 1}, "hom_dimension": 2},
        {"momentum_degree": 4, "theta_level": 28, "channels": {"00010": 2, "10002": 1}, "hom_dimension": 3},
        {"momentum_degree": 5, "theta_level": 30, "channels": {"00100": 1}, "hom_dimension": 1},
        {"momentum_degree": 6, "theta_level": 32, "channels": {}, "hom_dimension": 0},
    ]
    # Two explicit old-relation vectors at the null frame.
    transverse = sum(1 << bit for bit in (0, 1, 2, 3))
    relation = sum(1 << bit for bit in (0, 1, 2, 10))
    assert old_p_g_twice(transverse) == {}
    assert old_p_g_twice(relation) == {}
    assert interior_p(relation) == {sum(1 << bit for bit in (0, 1, 2)): -1}
    blob = GAMMA.read_bytes()
    assert blob[:8] == b"SQPGATE1"
    gamma = np.frombuffer(blob, dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    charge = np.zeros((32, 32), dtype=np.int64)
    for a in range(32):
        charge[a, 31 - a] = sign(a)
    q0 = form_source(gamma, charge, (6, 7, 8, 9), 16)
    q1 = form_source(gamma, charge, (6, 7, 8), 8)
    for order in range(1, 6):
        q0 = wedge_l(q0, order)
    for order in range(1, 5):
        q1 = wedge_l(q1, order)
    assert len(q0) == len(q1) == 2002
    assert all(mask.bit_count() == 12 for mask in q0)
    assert all(mask.bit_count() == 10 for mask in q1)
    receipt = {
        "schema": "p06-grade20-curvature-parameter-inventory-v1",
        "passed": True,
        "grade_definition": "theta degree minus 2 times momentum degree",
        "context": "A grade24 map on G4 composed with old P_G of momentum degree2 has parameter grade20.",
        "complete_Hom_inventory": inventories,
        "source_level_old_relation_canaries": {
            "p": "v1",
            "transverse_kernel_A": "v1 wedge v2 wedge v3 wedge v4",
            "mixed_kernel_A": "w1 wedge v1 wedge v2 wedge v3",
            "twice_P_G_on_both": 0,
            "q0_theta20_L5_Z4_on_transverse_support": len(q0),
            "q0_first": list(min(q0.items())),
            "q1_theta22_L4_Z3_on_mixed_support": len(q1),
            "q1_first": list(min(q1.items())),
            "inference": "The q0 sample lifts to a regular kernel section and excludes q0 source-level descent. The q1 mixed sample belongs only to the extra pointwise null kernel and does not exclude q1 intrinsic descent.",
            "q1_regular_kernel_valid": False,
            "q1_supersession": "The prior q1 exclusion is retracted: over the polynomial/DVR ring ker P_G=ker i_p, so the q1 map i_p A annihilates the actual regular kernel.",
        },
        "smallest_open_source_level_relation_family": "q1 theta22: the unique i_p A channel is an intrinsic, potentially nonextendable G4 map. Test its C_sigma residual and h3 selector response.",
        "scope": "Exact character and two null source samples. Only the q0 sample gives a regular-kernel exclusion; the q1 sample is preserved as a rejected pointwise-kernel diagnostic. No C_sigma kernel, Fhat, or selector repair is claimed.",
        "input_sha256": {
            str(SOURCE.relative_to(ROOT)): sha(SOURCE),
            str(GAMMA.relative_to(ROOT)): sha(GAMMA),
        },
    }
    OUT.write_text(json.dumps(receipt, indent=2) + "\n")
    print(OUT)
    print(sha(OUT))


if __name__ == "__main__":
    main()
