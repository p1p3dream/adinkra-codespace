#!/usr/bin/env python3
"""Exact leading high-envelope probe for strict three-form parent, two source 16 maps."""

from __future__ import annotations

import hashlib
import itertools
import json
import struct
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import vector_grade14_odd16_n2_probe as raw
import vector_grade14_strict_source_high_row_exact as high
import vector_grade14_strict_source_longitudinal_v1 as long
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
from vector_grade14_weyl_reduction import pairing

OUT = ROOT / "results/direct_splitting_form165_strict_odd16_leading_20261031/receipt.json"
SOURCE_THEOREM = ROOT / "docs/constrained-construction-physical-socle-actual-two-constraint-bridge-20260913.md"
SOURCE_THEOREM_SHA = "b822d40676463c27d05e462fe134f129dd9c6f316983889f676e2bad0085c00c"
SOURCE_COVARIANCE = ROOT / "results/direct_splitting_grade14_dual_source_covariance_independent_audit_20261031/receipt.json"
SOURCE_COVARIANCE_SHA = "ee26a69ef8cc80e5c4d453a5b381c1f18cda6df190a4fa40b223e73fc184f8b7"


def zint(v):
    z = int(round(v.real)), int(round(v.imag))
    if complex(*z) != v:
        raise AssertionError("nonintegral coefficient")
    return z


def source_bivector_covariance(gamma):
    mats = []
    for monomial in gamma:
        m = np.zeros((16, 16), dtype=complex)
        for column, (row, value) in enumerate(monomial):
            m[row, column] = complex(*value)
        mats.append(m)
    pairs = list(itertools.combinations(range(9), 2))
    index = {pair: n for n, pair in enumerate(pairs)}
    coupling = {pair: mats[pair[1]] @ mats[pair[0]] for pair in pairs}
    checks = 0
    mutation_detected = False
    for r, s in pairs:
        # This order is pinned by raw.check_source_covariance: apply Gamma_s,
        # then Gamma_r. The opposite order is a sign mutation, not the source
        # spinor action used by the saved source maps.
        generator = mats[r] @ mats[s]
        for alpha in range(16):
            lhs = np.zeros((36, 16), dtype=complex)
            for n, (i, j) in enumerate(pairs):
                lhs[n] += generator @ coupling[i, j][:, alpha]
                for slot, k in enumerate((i, j)):
                    if k not in (r, s):
                        continue
                    new = s if k == r else r
                    ordered = (new, j) if slot == 0 else (i, new)
                    if ordered[0] == ordered[1]:
                        continue
                    target = tuple(sorted(ordered))
                    sign = 1 if ordered == target else -1
                    lhs[index[target]] += (-2 if k == r else 2) * sign * coupling[i, j][:, alpha]
            rhs = np.array([coupling[pair] @ generator[:, alpha] for pair in pairs])
            if not np.array_equal(lhs, rhs):
                raise AssertionError(f"36-source Lie covariance {(r,s,alpha)}")
            checks += 36 * 16
            if (r, s, alpha) == (0, 1, 0):
                wrong = mats[s] @ mats[r]
                wrong_rhs = np.array([coupling[pair] @ wrong[:, alpha] for pair in pairs])
                mutation_detected = not np.array_equal(lhs, wrong_rhs)
    if not mutation_detected:
        raise AssertionError("spinor-generator order mutation undetected")
    return checks, mutation_detected


def operators(t):
    g = np.array(struct.unpack_from("<11264h", cd.GAMMA.read_bytes(), 72),
                 dtype=np.int64).reshape(11, 32, 32)
    c = np.zeros((32, 32), dtype=np.int64)
    for a in range(32):
        c[a, 31-a] = -1 if (a & 21).bit_count() & 1 else 1
    screen = json.loads(cd.SCREEN.read_text())["physical_to_canonical_screen"]
    h = [sum(complex(*phase) * g[int(axis)] for axis, phase in entry.items())
         for entry in screen]
    result = {}
    matrices = {}
    for i, j in itertools.combinations(range(9), 2):
        a = c @ g[1] @ h[i] @ h[j]
        matrices[i, j] = a
        if not np.array_equal(a.T, -a) or np.any(a[:16, :]) or np.any(a[16:, :16]):
            raise AssertionError("not a pure active bivector")
        words = {}
        for old_a in range(16, 32):
            for old_b in range(old_a+1, 32):
                if not a[old_a, old_b]:
                    continue
                aa, sa = t[old_a]
                bb, sb = t[old_b]
                coeff = cd.zscale(zint(a[old_a, old_b]), sa*sb)
                if aa > bb:
                    aa, bb = bb, aa
                    coeff = cd.zscale(coeff, -1)
                if not (16 <= aa < bb):
                    raise AssertionError("charge-dual active block")
                metric, degree = pairing(aa, bb)
                if degree:
                    raise AssertionError("active metric depends on s")
                words[(aa-16, bb-16)] = (coeff, metric)
        if len(words) != 8:
            raise AssertionError("unexpected operator support")
        result[(i, j)] = words
    checks = 0
    for r, s in itertools.combinations(range(9), 2):
        k = -(h[r] @ h[s]).T
        for i, j in matrices:
            lhs = k @ matrices[i, j] + matrices[i, j] @ k.T
            rhs = np.zeros((32, 32), dtype=complex)
            for slot, old in enumerate((i, j)):
                if old not in (r, s):
                    continue
                new = s if old == r else r
                ordered = (new, j) if slot == 0 else (i, new)
                if ordered[0] == ordered[1]:
                    continue
                target = tuple(sorted(ordered))
                sign = 1 if ordered == target else -1
                rhs += (-2 if old == r else 2) * sign * matrices[target]
            if not np.array_equal(lhs, rhs):
                raise AssertionError(f"36-operator Lie covariance {(r,s,i,j)}")
            checks += 1024
    return result, checks


def act(v, words):
    out = {}
    for key, value in v.items():
        state, radical = key >> 8, key & 255
        for (a, b), (coefficient, metric) in words.items():
            step1, middle = cd.g_act(b, state)
            step2, target = cd.g_act(a, middle)
            if step1*step2:
                k = (target << 8) | radical
                z = cd.zscale(raw.zmul(coefficient, value), step1*step2)
                out[k] = raw.zadd(out.get(k, (0, 0)), z)
            if metric:
                z = cd.zscale(raw.zmul(coefficient, value), -metric)
                out[key] = raw.zadd(out.get(key, (0, 0)), z)
    return {k: z for k, z in out.items() if z != (0, 0)}


def main():
    for path, digest in ((cd.GAMMA, cd.GAMMA_SHA), (cd.SCREEN, cd.SCREEN_SHA),
                         (cd.SERIES, cd.SERIES_SHA), (cd.JOIN, cd.JOIN_SHA),
                         (SOURCE_THEOREM, SOURCE_THEOREM_SHA),
                         (SOURCE_COVARIANCE, SOURCE_COVARIANCE_SHA)):
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise AssertionError(f"bound input drift {path}")
    t = cd.charge_dual()
    ops, operator_lie_checks = operators(t)
    transverse = cd.read_l(t)
    _, inverse = cd.read_join()
    gamma, _ = raw.read_gamma_maps()
    source_lie_checks, mutation_detected = source_bivector_covariance(gamma)
    needed = {}
    for i, j in ops:
        mid, c1 = gamma[i][0]
        beta, c2 = gamma[j][mid]
        needed[(i, j)] = (beta, raw.zmul(c2, c1))
    channels = {}
    for beta in sorted({v[0] for v in needed.values()}):
        channels[beta] = [high.act_channel(x, 44, transverse, inverse)
                          for x in raw.source_channels(t, beta)]
    outputs = [{}, {}]
    for pair, (beta, sigma) in needed.items():
        for n in range(2):
            image = act(channels[beta][n], ops[pair])
            for key, value in image.items():
                z = raw.zmul(sigma, value)
                outputs[n][key] = raw.zadd(outputs[n].get(key, (0, 0)), z)
    outputs = [{k: v for k, v in x.items() if v != (0, 0)} for x in outputs]
    projected = [high.project6(x) for x in outputs]
    witness = long.first_rank_two(projected)
    if [len(x) for x in projected] != [64, 64] or witness is None:
        raise AssertionError("strict 165 high-envelope rank-two gate")
    report = {
        "schema": "strict-threeform165-odd16-leading-high-probe-v1",
        "passed": True,
        "source": "36 bivector couplings (v1 wedge H_i wedge H_j) tensor y_k(Sigma_ij alpha), k=4,2, alpha=0",
        "source_component_type16_in_Csigma": "Each of the 36 coefficients is y_k(Gamma_j Gamma_i alpha), where y4,y2 are the saved O-integral scalar-K type16 maps. The pinned source theorem makes M_sigma and N_old identically zero on the complete K16 isotypic over O, so membership is componentwise before L165.",
        "source_theorem_sha256": SOURCE_THEOREM_SHA,
        "grade14_source_covariance_sha256": SOURCE_COVARIANCE_SHA,
        "operator": "C Gamma_v1 Gamma_Hi Gamma_Hj, charge-dual T, active Weyl bivector",
        "needed_source_spinor_columns": sorted(channels),
        "operator_support_each": [len(x) for x in ops.values()],
        "raw_support": [len(x) for x in outputs],
        "projected_support": [len(x) for x in projected],
        "exact_rank2_minor": witness,
        "source_lie_coordinate_checks": source_lie_checks,
        "operator_dual_D_lie_entry_checks": operator_lie_checks,
        "wrong_spinor_generator_order_mutation_detected": mutation_detected,
        "boundary": "A bounded alpha0 leading high-envelope probe with exact 36-source Lie covariance. An independent full operator/source variance audit and intrinsic Fhat lattice overlap are still needed before a quotient theorem.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"projected_support": report["projected_support"],
                      "rank2": witness is not None,
                      "receipt": str(OUT.relative_to(ROOT))}))


if __name__ == "__main__":
    main()
