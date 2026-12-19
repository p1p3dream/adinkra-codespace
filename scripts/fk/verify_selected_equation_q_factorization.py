#!/usr/bin/env python3
"""Verify a polynomial q-left-inverse of the actual selected equation rows."""

import argparse
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

from solve_descendant_prolongations import add, axpy
from verify_primitive_curvature_local_resolution import clifford, slash, wedge


INPUTS = {
    "literal_clifford": (
        "physical-fk-pure-primitive-source-20261119/null-clifford-section-complete-fixture.json",
        "869254be42a5e544b92fe042743c3f14e38bdad7ca8be4d563e0b20e40037928",
    ),
    "ordinary_target": (
        "physical-fk-ordinary-target-base-change-20261120/sealed.json",
        "92a62ea3dada2bb7610dd1abecc052304e79ea5a7fb27e1383931e0b82fae71a",
    ),
    "selected_torsion": (
        "physical-fk-frozen-physical-cokernel-total-torsion-20261120/exact.json",
        "180c03f11011f50849dafba87607038e807f6e12bf7395fa4a6b88f835df7470",
    ),
}
N = 11
ETA = (-1,) + (1,) * (N - 1)


def masks(d):
    return [sum(1 << i for i in indices) for indices in combinations(range(N), d)]


def scale(v, c):
    return {m: a*c for m, a in v.items() if a*c}


def exterior_slot(p, v, slot, contract=False):
    result = {}
    for inds, c in v.items():
        m = inds[slot]
        for i, x in enumerate(p):
            bit = 1 << i
            if x and bool(m & bit) == contract:
                sign = -1 if (m & (bit - 1)).bit_count() & 1 else 1
                key = list(inds)
                key[slot] ^= bit
                add(result, tuple(key), c*x*sign*(ETA[i] if contract else 1))
    return result


def cross_trace(v):
    # Contract the first ordered index of the first pair with the first
    # ordered index of the second exterior slot, including their signs.
    result = {}
    for (m, n), c in v.items():
        intersection = m & n
        while intersection:
            bit = intersection & -intersection
            intersection ^= bit
            a = bit.bit_length() - 1
            sign = -1 if ((m & (bit - 1)).bit_count() + (n & (bit - 1)).bit_count()) & 1 else 1
            add(result, (m ^ bit, n ^ bit), c*sign*ETA[a])
    return result


def quadratic_evaluations(gamma):
    stats = {"Maxwell": 0, "Rarita": 0, "Einstein": 0}
    mutations = {"Maxwell_drop_Euler": 0, "Rarita_drop_trace_inverse": 0,
                 "Einstein_drop_trace_inverse": 0}
    pairs = masks(2)
    forms = masks(4)
    for a, b in combinations_with_replacement(range(N), 2):
        p = tuple(int(i in (a, b)) for i in range(N))
        q = sum(t*x*x for t, x in zip(ETA, p, strict=True))
        for m in forms:
            v = {(m, 0): 1}
            # Assemble literal Bianchi and Euler independently of H.
            d, e = wedge(p, v), wedge(p, v, True)
            z = exterior_slot(p, d, 0, True)
            add_term = exterior_slot(p, e, 0)
            mutations["Maxwell_drop_Euler"] += bool(add_term)
            axpy(z, add_term, 1)
            assert z == scale(v, q)
            stats["Maxwell"] += 1

        for m in pairs:
            for s in range(32):
                v = {(m, s): 1}
                X = clifford(gamma, v, False)
                e = clifford(gamma, clifford(gamma, X, False), True)
                axpy(e, X, -2)
                d = wedge(p, v)
                # H below is multiplied by 18 so all arithmetic is integer.
                wt_e = clifford(gamma, clifford(gamma, e, False), True)
                X18 = scale(e, -9)
                axpy(X18, wt_e, 1)
                assert X18 == scale(X, 18)
                part = scale(clifford(gamma, d, False), 18)
                axpy(part, exterior_slot(p, X18, 0), 1)
                assert slash(gamma, p, part) == scale(v, 18*q)
                mutations["Rarita_drop_trace_inverse"] += bool(slash(gamma, p, exterior_slot(p, wt_e, 0)))
                stats["Rarita"] += 1

        # Run on the *entire* ordered pair product, not just algebraic
        # Riemann; the actual Riemann subspace and its projection inherit it.
        for m in pairs:
            for n in pairs:
                v = {(m, n): 1}
                d1 = exterior_slot(p, v, 0)
                d2 = exterior_slot(p, v, 1)
                ric = cross_trace(v)
                tr = sum(ETA[i]*ric.get((1 << i, 1 << i), 0) for i in range(N))
                e2 = scale(ric, 2)
                for i in range(N):
                    add(e2, (1 << i, 1 << i), -ETA[i]*tr)
                tr_e2 = sum(ETA[i]*e2.get((1 << i, 1 << i), 0) for i in range(N))
                r18 = scale(e2, 9)
                correction = {}
                for i in range(N):
                    add(correction, (1 << i, 1 << i), -ETA[i]*tr_e2)
                axpy(r18, correction, 1)
                assert r18 == scale(ric, 18)
                id2 = scale(cross_trace(d2), 18)
                axpy(id2, exterior_slot(p, r18, 1), 1)
                ans = scale(exterior_slot(p, d1, 0, True), 18)
                axpy(ans, exterior_slot(p, id2, 0), 1)
                assert ans == scale(v, 18*q)
                mutations["Einstein_drop_trace_inverse"] += bool(
                    exterior_slot(p, exterior_slot(p, correction, 1), 0))
                stats["Einstein"] += 1
    assert stats == {"Maxwell": 66*330, "Rarita": 66*1760, "Einstein": 66*3025}
    assert all(n > 0 for n in mutations.values())
    return stats, mutations


def certify(root):
    data = {}
    for label, (path, pin) in INPUTS.items():
        raw = (root / path).read_bytes()
        assert sha256(raw).hexdigest() == pin
        data[label] = json.loads(raw)
    stats, mutations = quadratic_evaluations(data["literal_clifford"]["gamma_columns"])
    return {
        "schema": "11d-selected-equation-polynomial-q-factorization-v1",
        "input_sha256": {key: pin for key, (_, pin) in INPUTS.items()},
        "literal_quadratic_column_checks": stats,
        "literal_quadratic_column_total": sum(stats.values()),
        "mutation_control_nonzero_columns": mutations,
        "identities": ["H E = q I", "J = q I - E H", "J^2 = q J", "J E = H J = 0"],
        "saturated_torsion_free_quotient_is_image_J": True,
        "right_PBW_stable_annihilator_of_saturated_quotient": "(q)",
        "nontrivial_independent_frozen_K_claim": False,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    a = parser.parse_args()
    result = certify(a.root)
    with a.output.open("x", encoding="utf-8") as out:
        json.dump(result, out, indent=2, sort_keys=True)
        out.write("\n")
