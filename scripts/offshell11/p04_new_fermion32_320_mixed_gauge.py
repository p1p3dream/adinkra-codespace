#!/usr/bin/env python3
"""Exact mixed 32+320 metric gauge and cross-channel gate."""
from __future__ import annotations

import hashlib
import itertools
import json
import random
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from certify_charge_channel_basis import product
from p04_aux330_composition_screen import ETA
from p04_aux330_variance_canary import spin_action, vector_action
import p04_new_fermion320_six_clebsch as w320

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
OUT = BASE / "new_fermion32_320_mixed_gauge.json"
G, C = w320.G, w320.C


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source32(map_index, tensor, momentum, spin):
    out = defaultdict(int)
    if map_index == 0:
        trace = sum(ETA[u] * z for (u, v), z in tensor.items() if u == v)
        target, sign = G[momentum][spin]
        out[target] += trace * sign
    elif map_index == 1:
        for (u, v), value in tensor.items():
            if v == momentum:
                target, sign = G[u][spin]
                out[target] += value * ETA[v] * sign
    else:
        raise ValueError(map_index)
    return {key: value for key, value in out.items() if value}


def covariance32(map_index, axes, momentum, spin, generator):
    tensor = w320.seed("metric", axes)
    lhs = defaultdict(int)
    for s, value in source32(map_index, tensor, momentum, spin).items():
        target, factor = spin_action(G, *generator, s)
        lhs[target] += factor * value
    rhs = defaultdict(int)
    for indices, value in w320.act_tensor(tensor, generator).items():
        for s, z in source32(map_index, {indices: value}, momentum, spin).items():
            rhs[s] += z
    for target, factor in vector_action(*generator, momentum, False):
        for s, z in source32(map_index, tensor, target, spin).items():
            rhs[s] += factor * z
    target, factor = spin_action(G, *generator, spin)
    for s, z in source32(map_index, tensor, momentum, target).items():
        rhs[s] += factor * z
    return ({s: v for s, v in lhs.items() if v} ==
            {s: v for s, v in rhs.items() if v})


def rank_mod(rows, prime):
    a = [[x % prime for x in row] for row in rows]
    rank = 0
    for col in range(len(a[0])):
        pivot = next((i for i in range(rank, len(a)) if a[i][col]), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        inverse = pow(a[rank][col], -1, prime)
        a[rank] = [(x * inverse) % prime for x in a[rank]]
        for i in range(rank + 1, len(a)):
            factor = a[i][col]
            a[i] = [(x - factor * y) % prime for x, y in zip(a[i], a[rank])]
        rank += 1
        if rank == len(a):
            break
    return rank


def main():
    inventory = json.loads((BASE / "new_fermion_rep_independent_audit.json").read_text())
    assert inventory["passed"]
    hom32 = inventory["Hom_rows"]
    assert hom32["scalar1"]["momentum_linear_Hom"]["S32"] == 1
    assert hom32["hook1"]["momentum_linear_Hom"]["S32"] == 1
    assert hom32["form11"]["constant_Hom"]["S32"] == 1
    metric_axes = list(itertools.combinations_with_replacement(range(11), 2))
    rng = random.Random(3232026)
    checked = {"all55_sampled": 0, "full_J01": 0}
    for generator in itertools.combinations(range(11), 2):
        for _ in range(8):
            axes = rng.choice(metric_axes)
            p, spin = rng.randrange(11), rng.randrange(32)
            for k in range(2):
                assert covariance32(k, axes, p, spin, generator)
                checked["all55_sampled"] += 1
    for axes in metric_axes:
        for p in range(11):
            for spin in range(32):
                for k in range(2):
                    assert covariance32(k, axes, p, spin, (0, 1))
                    checked["full_J01"] += 1

    # Z_beta(chi)_a=(C Gamma_a)_{beta,s}chi_s is X0(j chi).
    c_inverse = [None] * 32
    cg_inverse = []
    for s, (beta, sign) in enumerate(C):
        c_inverse[beta] = (s, sign)
    for a in range(11):
        inverse = [None] * 32
        for s, (beta, sign) in enumerate(product(C, G[a])):
            inverse[beta] = (s, sign)
        assert all(entry is not None for entry in inverse)
        cg_inverse.append(inverse)
    assert all(entry is not None for entry in c_inverse)

    # A rank-two source witness uses h00 and h01 at p=e0.
    seed00 = [source32(k, w320.seed("metric", (0, 0)), 0, 0)
              for k in range(2)]
    seed01 = [source32(k, w320.seed("metric", (0, 1)), 0, 0)
              for k in range(2)]
    source_minor = [[seed00[k].get(17, 0) for k in range(2)],
                    [seed01[k].get(17, 0) for k in range(2)]]
    assert rank_mod(source_minor, 65521) == rank_mod(source_minor, 65519) == 2

    # Five columns: three complete W320 metric maps, then two W32 metric maps.
    # The last two columns are multiplied by 11 to share the P320 denominator.
    coefficients = (Fraction(1, 2), Fraction(1, 2), Fraction(-1, 2),
                    Fraction(0), Fraction(1, 22))
    gauge_basis = []
    pivots = []
    checked_cells = 0
    transverse_residual_nonzero = 0
    longitudinal_residual_nonzero = 0
    first_longitudinal = None
    for axes in [(0, u) for u in range(11)]:
        tensor = w320.seed("metric", axes)
        for charge in range(32):
            sources320 = [w320.projected_vector("metric", k, axes, 0, charge)
                          for k in range(3)]
            sources32 = [source32(k, tensor, 0, charge) for k in range(2)]
            for a in range(11):
                for beta in range(32):
                    s320, sign320 = c_inverse[beta]
                    s32, sign32 = cg_inverse[a][beta]
                    row = [ETA[a] * sign320 * v[32 * a + s320]
                           for v in sources320]
                    row += [11 * sign32 * v.get(s32, 0) for v in sources32]
                    residual = sum(x * y for x, y in zip(coefficients, row))
                    checked_cells += 1
                    if a:
                        transverse_residual_nonzero += bool(residual)
                        if rank_mod(gauge_basis + [row], 65521) > len(gauge_basis):
                            gauge_basis.append(row)
                            pivots.append((axes, charge, a, beta, row))
                    elif residual:
                        longitudinal_residual_nonzero += 1
                        if first_longitudinal is None:
                            first_longitudinal = (axes, charge, beta, str(residual))
    assert checked_cells == 11 * 32 * 11 * 32
    assert transverse_residual_nonzero == 0
    assert longitudinal_residual_nonzero == 352
    assert len(gauge_basis) == 3
    assert rank_mod(gauge_basis, 65519) == 3
    assert gauge_basis == [[-1, -1, -1, 11, 11],
                           [10, 0, 11, 0, 11],
                           [-1, 0, 0, 0, 11]]

    axes = (1, 10)
    sources320 = [w320.projected_vector("metric", k, axes, 0, 0)
                  for k in range(3)]
    sources32 = [source32(k, w320.seed("metric", axes), 0, 0) for k in range(2)]
    a, beta = 1, 0
    s320, sign320 = c_inverse[beta]
    s32, sign32 = cg_inverse[a][beta]
    cross = [ETA[a] * sign320 * v[32 * a + s320] for v in sources320]
    cross += [11 * sign32 * v.get(s32, 0) for v in sources32]
    assert cross == [0, 0, -11, 0, 0]
    assert sum(x * y for x, y in zip(coefficients, cross)) == Fraction(11, 2)
    assert rank_mod(gauge_basis + [cross], 65521) == 4
    assert rank_mod(gauge_basis + [cross], 65519) == 4

    result = {
        "passed": True,
        "fermion": "W32 plus W320; W1408 remains optional for later A-to-A rank",
        "same_grade_degrees": {"old_boson_to_W": 1, "W_to_form11_auxiliary": 0},
        "W32_metric_maps": ["(tr h) Gamma(p) epsilon",
                             "Gamma(h dot p) epsilon"],
        "W32_form11_return": "Z_beta(chi)_a=(C Gamma_a)_{beta,s}chi_s=X0_beta(j chi)_a",
        "W32_covariance_checks": checked,
        "W32_exact_source_minor": source_minor,
        "W32_source_rank_two_primes": {"65521": 2, "65519": 2},
        "joint_gauge_rows": [list(row) for row in gauge_basis],
        "joint_gauge_pivots": [(list(h), charge, a, beta, row)
                               for h, charge, a, beta, row in pivots],
        "joint_transverse_gauge_rank_two_primes": {"65521": 3, "65519": 3},
        "exact_cells": checked_cells,
        "exact_transverse_cells": 11 * 32 * 10 * 32,
        "exact_transverse_nonzero_after_solution": transverse_residual_nonzero,
        "exact_longitudinal_nonzero_after_solution": longitudinal_residual_nonzero,
        "first_longitudinal_residual_numerator": first_longitudinal,
        "coefficient_vector": [str(x) for x in coefficients],
        "coefficient_convention": "First three columns are 11 P320 U_metric; last two are 11 U_spinor; output is X0 for W320 and C Gamma_a for W32. Divide each row by 11 for one ordered product; at charge pair (0,0), the anticommutator has two identical orders.",
        "frozen_cross_row": cross,
        "frozen_old_cross_coefficient": "-1",
        "new_cross_one_order_coefficient": "1/2",
        "new_cross_two_order_coefficient": "1",
        "augmented_gauge_plus_cross_rank_two_primes": {"65521": 4, "65519": 4},
        "scope": "Exact positive transverse-form11 gauge projection and one cross cell at p=e0. Longitudinal form11 residual remains and full membership in joint K_A across all auxiliary copies is not proved. Other A copies, old boson return, W gauge, A-to-A rank and full Q closure remain open.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                          for path in (BASE / "new_fermion320_six_clebsch.json",
                                       BASE / "new_fermion_rep_independent_audit.json",
                                       BASE / "new_fermion320_metric_gauge_minor.json",
                                       ROOT / "scripts/offshell11/p04_new_fermion320_six_clebsch.py")},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(checked, len(gauge_basis), transverse_residual_nonzero,
          longitudinal_residual_nonzero, cross)


if __name__ == "__main__":
    main()
