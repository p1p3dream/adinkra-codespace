#!/usr/bin/env python3
"""Exact gamma-traceless 320 slice of both displayed P04 cross defects."""
from __future__ import annotations

import hashlib
import itertools
import json
import mmap
import struct
from fractions import Fraction
from pathlib import Path

from certify_charge_channel_basis import product
from p04_aux330_composition_screen import ETA, gamma_data
from p04_aux330_variance_canary import spin_action, vector_action

ROOT = Path(__file__).resolve().parents[2]
LAYOUT_PATH = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"
LAYOUT = json.loads(LAYOUT_PATH.read_text())["formats"]["QGAUGEP1"]
SOURCE = ROOT / LAYOUT["path"]
OUT = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion320_cross_slice.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def gamma_trace(psi, gamma):
    result = [0] * 32
    for v in range(11):
        for s, value in enumerate(psi[v]):
            target, sign = gamma[v][s]
            result[target] += sign * value
    return result


def inclusion(spinor, gamma):
    result = [[0] * 32 for _ in range(11)]
    for v in range(11):
        for s, value in enumerate(spinor):
            target, sign = gamma[v][s]
            result[v][target] += ETA[v] * sign * value
    return result


def p32(psi, gamma):
    return [[Fraction(value, 11) for value in row]
            for row in inclusion(gamma_trace(psi, gamma), gamma)]


def check_covariance(gamma):
    # j:S->V tensor S and t:V tensor S->S are actual Spin(1,10) maps.
    checks = {"inclusion_basis": 0, "trace_basis": 0}
    for a, b in itertools.combinations(range(11), 2):
        for s in range(32):
            source = [int(t == s) for t in range(32)]
            j = inclusion(source, gamma)
            lhs = [[0] * 32 for _ in range(11)]
            for v in range(11):
                for target, factor in vector_action(a, b, v, False):
                    for t in range(32):
                        lhs[target][t] += factor * j[v][t]
                for t, value in enumerate(j[v]):
                    target, factor = spin_action(gamma, a, b, t)
                    lhs[v][target] += factor * value
            target, factor = spin_action(gamma, a, b, s)
            rhs = inclusion([factor * int(t == target) for t in range(32)], gamma)
            assert lhs == rhs
            checks["inclusion_basis"] += 1
        for v in range(11):
            for s in range(32):
                psi = [[0] * 32 for _ in range(11)]
                psi[v][s] = 1
                lhs = [0] * 32
                for target, factor in vector_action(a, b, v, False):
                    row = gamma_trace([[factor * int(u == target and t == s)
                                        for t in range(32)] for u in range(11)], gamma)
                    lhs = [x + y for x, y in zip(lhs, row)]
                target, factor = spin_action(gamma, a, b, s)
                row = gamma_trace([[factor * int(u == v and t == target)
                                    for t in range(32)] for u in range(11)], gamma)
                lhs = [x + y for x, y in zip(lhs, row)]
                tr = gamma_trace(psi, gamma)
                rhs = [0] * 32
                for t, value in enumerate(tr):
                    target, factor = spin_action(gamma, a, b, t)
                    rhs[target] += factor * value
                assert lhs == rhs
                checks["trace_basis"] += 1
    return checks


def main():
    assert sha(SOURCE) == LAYOUT["sha256"]
    gamma, charge = gamma_data()
    for s in range(32):
        seed = [int(t == s) for t in range(32)]
        assert gamma_trace(inclusion(seed, gamma), gamma) == [11 * x for x in seed]
    checks = check_covariance(gamma)
    # Omitting the vector metric in j is not a harmless normalization.
    wrong_metric_detected = False
    for s in range(32):
        source = [int(t == s) for t in range(32)]
        wrong = [[0] * 32 for _ in range(11)]
        for v in range(11):
            target, sign = gamma[v][s]
            wrong[v][target] = sign
        lhs = [[0] * 32 for _ in range(11)]
        for v in range(11):
            for target, factor in vector_action(0, 1, v, False):
                lhs[target] = [x + factor * y for x, y in zip(lhs[target], wrong[v])]
            for t, value in enumerate(wrong[v]):
                target, factor = spin_action(gamma, 0, 1, t)
                lhs[v][target] += factor * value
        target, factor = spin_action(gamma, 0, 1, s)
        rhs = [[0] * 32 for _ in range(11)]
        for v in range(11):
            new, sign = gamma[v][target]
            rhs[v][new] = factor * sign
        if lhs != rhs:
            wrong_metric_detected = True
            break
    assert wrong_metric_detected
    offsets = {array["name"]: array["offset"] for array in LAYOUT["arrays"]}
    with SOURCE.open("rb") as file:
        data = mmap.mmap(file.fileno(), 0, access=mmap.ACCESS_READ)

        def fb(alpha, v, s, b):
            cell = (alpha * 352 + 32 * v + s) * 231 + b
            return struct.unpack_from("<i", data, offsets["six_FB"] + 4 * cell)[0]

        def bf(alpha, b, v, s):
            cell = (alpha * 231 + b) * 352 + 32 * v + s
            return struct.unpack_from("<i", data, offsets["BF"] + 4 * cell)[0]

        forward = [[fb(0, v, s, 20) for s in range(32)] for v in range(11)]
        ywords = [product(gamma[0], gamma[v]) for v in range(11)]
        reverse = [[0] * 32 for _ in range(11)]
        for v in range(11):
            target, sign = ywords[v][0]
            reverse[v][target] = ETA[v] * sign

        def x_form1(psi):
            return 2 * ETA[1] * sum(sign * psi[1][s]
                                    for s, (target, sign) in enumerate(charge)
                                    if target == 0)

        def old_boson(psi):
            return 2 * sum(bf(0, 11, v, s) * psi[v][s]
                           for v in range(11) for s in range(32))

        f32, r32 = p32(forward, gamma), p32(reverse, gamma)
        f = (x_form1(forward), x_form1(f32))
        r = (old_boson(reverse), old_boson(r32))
        data.close()

    assert f == (-6, 0)
    assert r == (-4, Fraction(-36, 11))
    assert gamma_trace([[forward[v][s] - f32[v][s] for s in range(32)]
                        for v in range(11)], gamma) == [0] * 32
    assert gamma_trace([[reverse[v][s] - r32[v][s] for s in range(32)]
                        for v in range(11)], gamma) == [0] * 32
    f320 = f[0] - f[1]
    r320 = r[0] - r[1]
    assert (f320, r320) == (-6, Fraction(-8, 11))
    assert f[0] != f[1] and r[0] != r[1]
    # The unique momentum-linear scalar-to-W320 channel is explicit, not just
    # a character count.  The displayed scalar Y projects to twice this map.
    scalar_channel_checks = 0
    for spinor in range(32):
        y = [[0] * 32 for _ in range(11)]
        pspinor = [[0] * 32 for _ in range(11)]
        pspinor[0][spinor] = 1
        for v in range(11):
            target, sign = ywords[v][spinor]
            y[v][target] = ETA[v] * sign
        py, pp = p32(y, gamma), p32(pspinor, gamma)
        assert all(y[v][s] - py[v][s] == 2 * (pspinor[v][s] - pp[v][s])
                   for v in range(11) for s in range(32))
        assert pspinor[0][spinor] - pp[0][spinor] == Fraction(10, 11)
        scalar_channel_checks += 1
    checks["scalar_to_W320_spinor_basis"] = scalar_channel_checks
    result = {
        "passed": True,
        "representation": "W320=ker gamma_trace in V tensor S",
        "projector": "P32=j t/11, P320=I-P32; j_u=eta_u Gamma_u; t(psi)=sum_u Gamma_u psi_u",
        "checks": {**checks, "trace_inclusion_basis": 32, "gamma_trace_P320_two_witnesses": 64},
        "forward_witness": {"charge_pair": [0, 0], "old_boson_index": 20,
                            "auxiliary": "form11 X0 transverse e1", "full_six_FB_numerator": str(f[0]),
                            "W32_numerator": str(f[1]), "W320_numerator": str(f320),
                            "actual_W320_coefficient_after_dividing_by_6": str(f320 / 6)},
        "reverse_witness": {"charge_pair": [0, 0], "auxiliary": "scalar Y order0",
                            "old_boson_index": 11, "full_unit_Y_numerator": str(r[0]),
                            "W32_numerator": str(r[1]), "W320_numerator": str(r320),
                            "displayed_scalar_coefficient": "-135/22",
                            "actual_W320_coefficient": str(Fraction(-135, 22) * r320)},
        "scalar_to_W320_map": "P320(p_u epsilon), unique degree-one Spin(11) channel; rank32 at p=e0 from time component 10/11",
        "scalar_Y_projection_identity": "P320 Y_scalar(e0) = 2 P320(e0 tensor epsilon), all 32 spinor basis columns",
        "two_cross_cell_candidate_rank": 2,
        "two_cross_cell_candidate_diagonal": [str(Fraction(f320, 6)),
                                              str(Fraction(-135, 22) * r320)],
        "two_cross_cell_candidate_determinant": str(Fraction(f320, 6) * Fraction(-135, 22) * r320),
        "mutation_controls": {"discard_W320_changes_forward": True,
                              "discard_W320_changes_reverse": True,
                              "wrong_vector_metric_inclusion_fails_Lie_covariance": wrong_metric_detected},
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SOURCE, LAYOUT_PATH,
                                      ROOT / "scripts/offshell11/p04_aux330_composition_screen.py",
                                      ROOT / "scripts/offshell11/p04_aux330_variance_canary.py")},
        "scope": "Two exact nonnull cross-defect cells only. Nonzero W320 projections show a compatible channel, not a simultaneous correction, gauge descent, A-to-A rank, or full supersymmetry closure. W1408 is not tested by these cells."
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(f320, r320, checks)


if __name__ == "__main__":
    main()
