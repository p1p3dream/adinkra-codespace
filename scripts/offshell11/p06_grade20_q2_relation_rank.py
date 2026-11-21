#!/usr/bin/env python3
"""Exact null old-relation rank for all five grade20 q2 four-form channels."""

from __future__ import annotations

import hashlib
import itertools
import json
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

from p06_psi_q2_hom_inventory import VECTOR, add, decompose, sym_weights, tensor
from p06_curvature_fourform_grade26_hom_independent import fixture
from p06_grade20_curvature_parameter_inventory import ROOT, old_p_g_twice


OUT = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade20-q2-relation-rank.json"
INVENTORY = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade20-parameter-inventory.json"
INVENTORY_SHA = "419319e540e9481d01eefe882a3099ad67f866d0228d1d016eb790aa46595e17"
GRADE24_PREFLIGHT = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-preflight.json"
V = (1, 2, 3, 4, 5, 0, -5, -4, -3, -2, -1)
WEIGHT_10002 = (4, 2, 2, 2, 2)
WEIGHT_20010 = (6, 2, 2, 2, 0)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def vector_weight(index):
    v = V[index]
    return tuple(2 if v == k + 1 else -2 if v == -(k + 1) else 0
                 for k in range(5))


def raise_vector(index, root):
    v = V[index]
    if root < 4:
        k = root + 1
        if v == k + 1:
            return V.index(k), 1
        if v == -k:
            return V.index(-(k + 1)), -1
    elif v == 0:
        return V.index(5), 2
    elif v == -5:
        return V.index(0), -1
    return None


def raise_tensor(column, root):
    i, j, wedge = column
    result = defaultdict(int)
    for slot, vector in enumerate((i, j)):
        moved = raise_vector(vector, root)
        if moved is None:
            continue
        pair = [i, j]
        pair[slot] = moved[0]
        result[min(pair), max(pair), wedge] += moved[1]
    for slot, vector in enumerate(wedge):
        moved = raise_vector(vector, root)
        if moved is None:
            continue
        target = list(wedge)
        target[slot] = moved[0]
        if len(set(target)) != 4:
            continue
        inversions = sum(target[a] > target[b]
                         for a in range(4) for b in range(a + 1, 4))
        result[i, j, tuple(sorted(target))] += (
            moved[1] * (-1 if inversions & 1 else 1)
        )
    return {key: value for key, value in result.items() if value}


def main():
    assert sha(INVENTORY) == INVENTORY_SHA
    grade24_preflight = json.loads(GRADE24_PREFLIGHT.read_text())
    assert grade24_preflight["q0_source_terms"] == 364
    assert grade24_preflight["q0_scalar_beta_nonzero_components"] == 8
    inventory = json.loads(INVENTORY.read_text())
    assert inventory["complete_Hom_inventory"]["20"][2]["channels"] == {
        "00010": 2, "10002": 1, "20010": 2
    }
    fourform = Counter(add(*(VECTOR[i] for i in ids))
                       for ids in itertools.combinations(range(11), 4))
    domain = decompose(tensor(sym_weights(2), fourform))
    target_reps = fixture(24)
    assert {label: domain[label] for label in ("00010", "10002", "20010")} == {
        "00010": 2, "10002": 1, "20010": 1
    }
    assert {label: target_reps[label] for label in ("00010", "10002", "20010")} == {
        "00010": 1, "10002": 1, "20010": 2
    }
    # The fixed null p=v1 has ker P_G =
    # Lambda4(W9) plus p wedge Lambda3(W9) plus p wedge n wedge Lambda2(W9).
    assert 126 + 84 + 36 == 246
    assert 330 - 246 == 84
    a_10002 = (1, 2, 3, 4)  # v2 wedge v3 wedge v4 wedge v5
    a_20010 = (0, 1, 2, 3)  # p wedge v2 wedge v3 wedge v4
    assert old_p_g_twice(sum(1 << i for i in a_10002)) == {}
    assert old_p_g_twice(sum(1 << i for i in a_20010)) == {}
    target = WEIGHT_10002
    columns = [
        (i, j, wedge)
        for i in range(11) for j in range(i, 11)
        for wedge in __import__("itertools").combinations(range(11), 4)
        if tuple(vector_weight(i)[k] + vector_weight(j)[k]
                 + sum(vector_weight(v)[k] for v in wedge)
                 for k in range(5)) == target
    ]
    assert columns == [
        (0, 0, (1, 2, 3, 4)),
        (0, 1, (0, 2, 3, 4)),
        (0, 2, (0, 1, 3, 4)),
        (0, 3, (0, 1, 2, 4)),
        (0, 4, (0, 1, 2, 3)),
    ]
    raising_rows = []
    per_root = []
    for root in range(5):
        images = [raise_tensor(column, root) for column in columns]
        keys = sorted(set().union(*(set(image) for image in images)))
        rows = [[image.get(key, 0) for image in images] for key in keys]
        raising_rows.extend(rows)
        per_root.append(rows)
    assert per_root == [
        [[1, 1, 0, 0, 0]],
        [[0, 1, 1, 0, 0]],
        [[0, 0, 1, 1, 0]],
        [[0, 0, 0, 1, 1]],
        [],
    ]
    highest_10002 = [1, -1, 1, -1, 1]
    assert all(sum(row[i] * highest_10002[i] for i in range(5)) == 0
               for row in raising_rows)
    # Standard compact-invariant Hermitian form makes the five tensor
    # weight monomials orthogonal with positive norms. Nonzero overlap
    # with the unique highest line implies nonzero 10002 projection.
    assert highest_10002[0] != 0
    highest_20010 = (0, 0, a_20010)
    assert tuple(2 * vector_weight(0)[k]
                 + sum(vector_weight(v)[k] for v in a_20010)
                 for k in range(5)) == WEIGHT_20010
    assert all(not raise_tensor(highest_20010, root) for root in range(5))
    # The two 00010 source maps are p² A and p wedge i_p A.
    # At generic nonnull p=z, any transverse A has P_G A=0, while
    # p² A=A and its theta24 L3 Z4 source is nonzero. Thus the first
    # map does not descend through P_G over the polynomial/DVR family,
    # even though its pointwise null reduction vanishes.
    receipt = {
        "schema": "p06-grade20-q2-old-relation-rank-v1",
        "passed": True,
        "parameter_grade": 20,
        "q": 2,
        "theta_level": 24,
        "five_channels": {"00010": 2, "10002": 1, "20010": 2},
        "domain_irrep_multiplicities": {
            "00010": 2, "10002": 1, "20010": 1
        },
        "target_theta24_irrep_multiplicities": {
            "00010": 1, "10002": 1, "20010": 2
        },
        "null_kernel_decomposition": {
            "Lambda4_W9": 126,
            "p_wedge_Lambda3_W9": 84,
            "p_wedge_n_wedge_Lambda2_W9": 36,
        },
        "10002_weight_columns": [[i, j, list(wedge)] for i, j, wedge in columns],
        "10002_raising_rows": raising_rows,
        "10002_unique_highest_vector": highest_10002,
        "10002_relation_input": "A=v2 wedge v3 wedge v4 wedge v5 in ker P_G; p symmetric square tensor A has nonzero overlap with unique 10002 highest line",
        "20010_relation_input": "A=p wedge v2 wedge v3 wedge v4 in ker P_G; p symmetric square tensor A is itself the unique 20010 highest",
        "20010_schur_step": "The domain 20010 occurs once and theta24 contains two independent 20010 copies. The two nonzero equivariant embeddings send any nonzero highest vector to independent target-copy highest vectors. Therefore a linear combination vanishes on this relation input only when both coefficients are zero.",
        "relation_consequences": {
            "00010_scalar_p2_A": "forced zero for polynomial source-level descent: at p=z, p²=1 and transverse A is in ker P_G but L3 Z4(A) has 364 nonzero source terms",
            "00010_p_wedge_i_p_A": "equals P_G A, survives",
            "10002": "coefficient forced zero by relation input",
            "20010_two_target_copies": "both coefficients forced zero by highest relation input",
        },
        "effective_q2_source_level_descending_dimension_over_polynomial_momentum_family": 1,
        "p2A_intrinsic_warning": "Its pointwise value at s=0 is zero, but its s-adic source jet is not zero. The polynomial relation witness, not pointwise vanishing, excludes it from a source-level G4 map.",
        "remaining_line": "The P_G channel already supplied by T composed with P_G; no new q2 repair direction",
        "next_gate": "q3 theta26 has 00100 and 20100, one copy each. Test each on the complete null ker P_G decomposition before M_sigma/N_old or h3 right-Q.",
        "scope": "Source-level factorization through P_G over the full polynomial/DVR momentum family. Image-only descent modulo ker Fhat is a broader category not excluded here. No q3 or higher-grade theorem.",
        "input_sha256": {
            str(INVENTORY.relative_to(ROOT)): INVENTORY_SHA,
            str(GRADE24_PREFLIGHT.relative_to(ROOT)): sha(GRADE24_PREFLIGHT),
        },
    }
    OUT.write_text(json.dumps(receipt, indent=2) + "\n")
    print(OUT)
    print(sha(OUT))


if __name__ == "__main__":
    main()
