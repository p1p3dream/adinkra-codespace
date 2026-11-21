#!/usr/bin/env python3
"""Complete grade22 regular-G4 source relation inventory and q2 projection canaries."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import Counter, defaultdict
from pathlib import Path

from p06_psi_q2_hom_inventory import VECTOR, add, decompose, sym_weights, tensor
from p06_curvature_fourform_grade26_hom_independent import fixture
from p06_grade20_q2_relation_rank import V, vector_weight, raise_vector, raise_tensor


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade22-regular-relation-inventory.json"
INVENTORY = BASE / "actual-image-curvature-fourform-grade20-parameter-inventory.json"
G20_RELATION = BASE / "actual-image-curvature-fourform-grade20-relation-independent-audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def act(state: dict, root: int) -> dict:
    result = defaultdict(int)
    for column, value in state.items():
        for target, factor in raise_tensor(column, root).items():
            result[target] += value * factor
    return {key: value for key, value in result.items() if value}


def combine(left: dict, right: dict, sign: int = 1) -> dict:
    result = defaultdict(int, left)
    for key, value in right.items():
        result[key] += sign * value
    return {key: value for key, value in result.items() if value}


def bracket(a, b):
    return lambda state: combine(a(b(state)), b(a(state)), -1)


def main() -> None:
    inventory = json.loads(INVENTORY.read_text())
    assert inventory["passed"]
    expected = [
        {"00010": 1}, {"00100": 1},
        {"00010": 2, "10002": 1, "20010": 1},
        {"00100": 1}, {"00010": 2},
    ]
    assert [row["channels"] for row in inventory["complete_Hom_inventory"]["22"][:5]] == expected
    assert inventory["complete_Hom_inventory"]["22"][5]["channels"] == {}
    fourform = Counter(add(*(VECTOR[i] for i in ids)) for ids in itertools.combinations(range(11), 4))
    multiplicities = []
    for q, wanted in enumerate(expected):
        domain = decompose(tensor(sym_weights(q), fourform))
        target = fixture(22 + 2 * q)
        observed = {label: (domain[label], target[label]) for label in wanted}
        assert {label: observed[label][0] * observed[label][1] for label in wanted} == wanted
        multiplicities.append(observed)
    assert multiplicities == [
        {"00010": (1, 1)}, {"00100": (1, 1)},
        {"00010": (2, 1), "10002": (1, 1), "20010": (1, 1)},
        {"00100": (1, 1)}, {"00010": (2, 1)},
    ]

    # The nonnull transverse A=v1 v2 v3 v4 lies in ker i_p=ker P_G at p=z.
    # Its q2 field tensor is P=z^2 tensor A. A nonzero projection into
    # either q2 hook irrep excludes that channel from regular relation descent.
    A = (0, 1, 2, 3)
    P = {(5, 5, A): 1}
    E = [lambda state, root=root: act(state, root) for root in range(5)]
    E1 = E[4]
    for root in (3, 2, 1, 0):
        E1 = bracket(E[root], E1)
    assert E1(P) == {(0, 5, A): 4}
    assert E1(E1(P)) == {(0, 0, A): 8}
    highest_20010 = {(0, 0, A): 1}
    assert all(not act(highest_20010, root) for root in range(5))
    # Compact invariant pairing makes root raising adjoint to lowering.
    # Thus E1^2 P=8 H_20010 proves nonzero 20010 projection of P.

    assert E1(E[4](P)) == {(0, 4, A): 8}
    weight_10002 = (4, 2, 2, 2, 2)
    columns = [(i, j, wedge)
               for i in range(11) for j in range(i, 11)
               for wedge in itertools.combinations(range(11), 4)
               if tuple(vector_weight(i)[axis] + vector_weight(j)[axis]
                        + sum(vector_weight(v)[axis] for v in wedge)
                        for axis in range(5)) == weight_10002]
    assert columns == [(0, 0, (1, 2, 3, 4)), (0, 1, (0, 2, 3, 4)),
                       (0, 2, (0, 1, 3, 4)), (0, 3, (0, 1, 2, 4)), (0, 4, A)]
    highest_10002 = dict(zip(columns, (1, -1, 1, -1, 1)))
    assert all(not act(highest_10002, root) for root in range(5))
    assert highest_10002[(0, 4, A)] == 1
    # E1 E5 P=8 at that sole coordinate. Its positive Hermitian pairing
    # with the unique 10002 highest vector is nonzero.

    # The two 00010 source covariants at q2 are p² A and P_G A.
    # At p=z on transverse A, the first is A and the second zero. The
    # same argument at q4 gives (p²)^2 A versus p² P_G A.
    # q0 A fails; q1 i_p A and q3 p² i_p A descend by i_p P_G=p² i_p.
    descending = [
        {"q": 1, "theta": 24, "label": "00100", "map": "i_p A", "new_intrinsic": True},
        {"q": 2, "theta": 26, "label": "00010", "map": "P_G A", "new_intrinsic": False},
        {"q": 3, "theta": 28, "label": "00100", "map": "p² i_p A=i_p P_G A", "new_intrinsic": False},
        {"q": 4, "theta": 30, "label": "00010", "map": "p² P_G A", "new_intrinsic": False},
    ]
    receipt = {
        "schema": "p06-grade22-fourform-regular-relation-inventory-v1",
        "passed": True,
        "graded_degree": 22,
        "complete_Hom_dimension": 9,
        "source_target_multiplicity_pairs_by_q": [{str(k): list(v) for k, v in row.items()} for row in multiplicities],
        "regular_kernel": "ker P_G=ker i_p over the polynomial/DVR domain; at generic nonnull p=z it is transverse Spin10 Lambda4 dimension210",
        "transverse_test": "p=z, A=v1 wedge v2 wedge v3 wedge v4, P=z² tensor A",
        "q2_20010_raise_canary": "E_e1² P=8(v1² tensor A), where v1² tensor A is the unique B5 20010 highest; compact invariant pairing proves nonzero 20010 projection",
        "q2_10002_raise_canary": "E_e1 E_e5 P=8(v1 v5 tensor A), whose coefficient in the unique B5 10002 highest is +1; compact invariant pairing proves nonzero 10002 projection",
        "q2_10002_highest_weight_columns": [[i, j, list(wedge)] for i, j, wedge in columns],
        "q2_10002_highest_coefficients": [highest_10002[column] for column in columns],
        "relation_descending_channels": descending,
        "relation_descending_dimension": len(descending),
        "fixed_common_parameter_parity": "For A'=w1 wedge B, dual boost gives source exponent j=(q−1+N−(10−2q)/2)/2=(N+2q−6)/2 and h=2N+2q−6, always even. Grade20 source h is odd, so this homogeneous grade22 family cannot cancel the grade20 h1/h3 targets directly.",
        "scope": "Complete grade22 polynomial source-level regular-G4 relation inventory. It does not classify image-only descent modulo ker Fhat, physical selector, other grades or nonhomogeneous architectures.",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in (INVENTORY, G20_RELATION)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
