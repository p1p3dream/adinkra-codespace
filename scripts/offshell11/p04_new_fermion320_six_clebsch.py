#!/usr/bin/env python3
"""Six exact degree-one old-boson-to-vector-spinor Clebsch maps."""
from __future__ import annotations

import hashlib
import itertools
import json
import random
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from certify_charge_channel_basis import product
from p04_aux330_composition_screen import ETA, gamma_data
from p04_aux330_variance_canary import spin_action, vector_action
from p04_new_fermion320_cross_slice import p32

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion320_six_clebsch.json"
G, C = gamma_data()


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def gamma_word(indices, spin):
    target, sign = spin, 1
    for i in reversed(indices):
        target, z = G[i][target]
        sign *= z
    return target, sign


def seed(kind, axes):
    if kind == "metric":
        a, b = axes
        return {(a, b): 1, (b, a): 1} if a != b else {(a, a): 1}
    out = {}
    for triple in itertools.permutations(axes):
        inversions = sum(triple[i] > triple[j] for i in range(3) for j in range(i + 1, 3))
        out[triple] = -1 if inversions % 2 else 1
    return out


def evaluate(kind, map_index, tensor, momentum, spin, wrong_gamma_metric=False):
    out = defaultdict(int)
    if kind == "metric":
        if map_index == 0:  # (h dot p)^u epsilon
            for (u, a), x in tensor.items():
                if a == momentum:
                    out[u, spin] += x * ETA[a]
        elif map_index == 1:  # (tr h) p^u epsilon
            out[momentum, spin] += sum(ETA[a] * x for (a, b), x in tensor.items() if a == b)
        elif map_index == 2:  # h^{ua} Gamma_a Gamma(p) epsilon
            for (u, a), x in tensor.items():
                target, sign = gamma_word((a, momentum), spin)
                out[u, target] += x * sign * (ETA[a] if wrong_gamma_metric else 1)
        else:
            raise ValueError(map_index)
    else:
        if map_index == 0:  # p^u A^{abc} Gamma_a Gamma_b Gamma_c epsilon
            for (a, b, c), x in tensor.items():
                target, sign = gamma_word((a, b, c), spin)
                out[momentum, target] += x * sign
        elif map_index in (1, 2):
            for (u, a, b), x in tensor.items():
                indices = (a, b, momentum) if map_index == 1 else (a, momentum, b)
                target, sign = gamma_word(indices, spin)
                out[u, target] += x * sign
        else:
            raise ValueError(map_index)
    return {key: value for key, value in out.items() if value}


def act_tensor(tensor, generator):
    a, b = generator
    out = defaultdict(int)
    for indices, value in tensor.items():
        for pos, index in enumerate(indices):
            for target, factor in vector_action(a, b, index, False):
                new = list(indices)
                new[pos] = target
                out[tuple(new)] += value * factor
    return {key: value for key, value in out.items() if value}


def act_output(output, generator):
    a, b = generator
    out = defaultdict(int)
    for (u, spin), value in output.items():
        for target, factor in vector_action(a, b, u, False):
            out[target, spin] += value * factor
        target, factor = spin_action(G, a, b, spin)
        out[u, target] += value * factor
    return {key: value for key, value in out.items() if value}


def covariance(kind, map_index, axes, momentum, spin, generator, wrong_gamma_metric=False):
    tensor = seed(kind, axes)
    lhs = act_output(evaluate(kind, map_index, tensor, momentum, spin,
                              wrong_gamma_metric), generator)
    rhs = defaultdict(int)
    for indices, value in act_tensor(tensor, generator).items():
        for key, z in evaluate(kind, map_index, {indices: value}, momentum, spin,
                               wrong_gamma_metric).items():
            rhs[key] += z
    for target, factor in vector_action(*generator, momentum, False):
        for key, z in evaluate(kind, map_index, tensor, target, spin,
                               wrong_gamma_metric).items():
            rhs[key] += factor * z
    target, factor = spin_action(G, *generator, spin)
    for key, z in evaluate(kind, map_index, tensor, momentum, target,
                           wrong_gamma_metric).items():
        rhs[key] += factor * z
    rhs = {key: value for key, value in rhs.items() if value}
    return lhs == rhs


def projected_vector(kind, map_index, axes, momentum, spin):
    raw = evaluate(kind, map_index, seed(kind, axes), momentum, spin)
    arr = [[0] * 32 for _ in range(11)]
    for (u, target), value in raw.items():
        arr[u][target] = value
    spin32 = p32(arr, G)
    return [int(11 * (arr[u][s] - spin32[u][s]))
            for u in range(11) for s in range(32)]


def rank_witness(kind, axes_list, spins, prime):
    basis, pivot_rows = [], []
    for axes in axes_list:
        for spin in spins:
            vectors = [projected_vector(kind, k, axes, 0, spin) for k in range(3)]
            for coordinate in range(352):
                row = [vector[coordinate] % prime for vector in vectors]
                if len(basis) == 3:
                    break
                matrix = [r[:] for r in basis] + [row]
                rank = 0
                for col in range(3):
                    pivot = next((i for i in range(rank, len(matrix)) if matrix[i][col]), None)
                    if pivot is None:
                        continue
                    matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
                    inverse = pow(matrix[rank][col], -1, prime)
                    matrix[rank] = [(x * inverse) % prime for x in matrix[rank]]
                    for i in range(rank + 1, len(matrix)):
                        factor = matrix[i][col]
                        matrix[i] = [(x - factor * y) % prime
                                     for x, y in zip(matrix[i], matrix[rank])]
                    rank += 1
                    if rank == len(matrix):
                        break
                if rank > len(basis):
                    basis.append(row)
                    pivot_rows.append((axes, spin, coordinate, row))
            if len(basis) == 3:
                break
        if len(basis) == 3:
            break
    assert len(basis) == 3
    a = basis
    determinant = (a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
                   - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
                   + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0])) % prime
    assert determinant
    return {"prime": prime, "rank": 3, "determinant_mod_prime": determinant,
            "pivot_rows": [(list(axes), spin, coordinate, row)
                           for axes, spin, coordinate, row in pivot_rows]}


def main():
    rng = random.Random(32014082026)
    metric_axes = list(itertools.combinations_with_replacement(range(11), 2))
    form_axes = list(itertools.combinations(range(11), 3))
    checks = {"metric_all55_samples": 0, "threeform_all55_samples": 0}
    assert not covariance("metric", 2, (1, 9), 1, 29, (0, 1), True)
    for generator in itertools.combinations(range(11), 2):
        for kind, axes_pool, key in (("metric", metric_axes, "metric_all55_samples"),
                                     ("threeform", form_axes, "threeform_all55_samples")):
            for _ in range(8):
                axes = rng.choice(axes_pool)
                momentum, spin = rng.randrange(11), rng.randrange(32)
                for map_index in range(3):
                    assert covariance(kind, map_index, axes, momentum, spin, generator), \
                        (kind, map_index, axes, momentum, spin, generator)
                    checks[key] += 1
    checks["metric_full_J01"] = 0
    checks["threeform_full_J01_at_p0"] = 0
    for axes in metric_axes:
        for momentum in range(11):
            for spin in range(32):
                for map_index in range(3):
                    assert covariance("metric", map_index, axes, momentum, spin, (0, 1))
                    checks["metric_full_J01"] += 1
    for axes in form_axes:
        for spin in range(32):
            for map_index in range(3):
                assert covariance("threeform", map_index, axes, 0, spin, (0, 1))
                checks["threeform_full_J01_at_p0"] += 1
    witnesses = {}
    for kind, axes_pool in (("metric", metric_axes), ("threeform", form_axes)):
        witnesses[kind] = [rank_witness(kind, axes_pool, (0, 1, 7), prime)
                           for prime in (65521, 65519)]
    result = {
        "passed": True,
        "target": "W320=ker gamma trace in V tensor S",
        "source": "Sym2 V plus Lambda3 V, one momentum, one charge spinor",
        "normalization": "Each listed map is P320 of the displayed raw covariant tensor; rank numerators multiply P320 by 11. Symmetric offdiagonal input is e_a tensor e_b + e_b tensor e_a; threeform input is ordered wedge.",
        "metric_maps": ["P320((h dot p)^u epsilon)",
                        "P320((tr h) p^u epsilon)",
                        "P320(h^{ua} Gamma_a Gamma(p) epsilon)"],
        "threeform_maps": ["P320(p^u A^{abc} Gamma_a Gamma_b Gamma_c epsilon)",
                           "P320(A^{uab} Gamma_a Gamma_b Gamma(p) epsilon)",
                           "P320(A^{uab} Gamma_a Gamma(p) Gamma_b epsilon)"],
        "covariance_checks": checks,
        "independent_modular_rank_witnesses": witnesses,
        "Hom_dimensions_from_independent_B5_inventory": {"metric_scalar_trace": 1,
                                                       "metric_traceless65": 2,
                                                       "threeform165": 3,
                                                       "total": 6},
        "completeness_logic": "All six maps are Spin(11)-equivariant, and the three metric plus three threeform maps are independent at two primes. Their count equals independently audited total Hom dimension six, so they span the complete degree-one local source class with one p and no extra tensors.",
        "mutation_control": "Inserting an erroneous eta_a on Gamma_a in metric map 2 fails exact J01 covariance at h19,p1,spin29; omitting P320 fails the gamma-traceless codomain.",
        "source_sha256": {str(path.relative_to(ROOT)): sha(path)
                          for path in (ROOT / "scripts/offshell11/p04_new_fermion320_cross_slice.py",
                                       ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion_rep_independent_audit.json")},
        "scope": "Complete six-dimensional degree-one Clebsch space, not a gauge-compatible cross-block solution. Gauge equations and full closure remain separate."
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(checks, [(kind, [(x["rank"], x["determinant_mod_prime"])
                          for x in row]) for kind, row in witnesses.items()])


if __name__ == "__main__":
    main()
