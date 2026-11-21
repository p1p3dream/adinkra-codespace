#!/usr/bin/env python3
"""Bounded strict parity-shifted spinor-parent scalar and odd16 first gate."""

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

OUT = ROOT / "results/direct_splitting_spinor_parent_strict_lowtype_20261031/receipt.json"
SOURCE_THEOREM = ROOT / "docs/constrained-construction-physical-socle-actual-two-constraint-bridge-20260913.md"
SOURCE_THEOREM_SHA = "b822d40676463c27d05e462fe134f129dd9c6f316983889f676e2bad0085c00c"
INCOMING = ROOT / "results/direct_splitting_grade14_strict_incoming_radical_20261031/receipt.json"
INCOMING_SHA = "a7f5dc9192255b2a3303b13c2fd24fd0d3818969032c51be04fa94569fef0e5d"
K9_COVARIANCE = ROOT / "results/direct_splitting_grade14_dual_source_covariance_independent_audit_20261031/receipt.json"
K9_COVARIANCE_SHA = "ee26a69ef8cc80e5c4d453a5b381c1f18cda6df190a4fa40b223e73fc184f8b7"


def zint(z):
    value = int(round(z.real)), int(round(z.imag))
    if complex(*value) != z:
        raise AssertionError("nonintegral Gaussian coefficient")
    return value


def frame():
    g = np.array(struct.unpack_from("<11264h", cd.GAMMA.read_bytes(), 72),
                 dtype=np.int64).reshape(11, 32, 32)
    c = np.zeros((32, 32), dtype=np.int64)
    for a in range(32):
        c[a, 31-a] = -1 if (a & 21).bit_count() & 1 else 1
    screen = json.loads(cd.SCREEN.read_text())["physical_to_canonical_screen"]
    h = [sum(complex(*phase) * g[int(axis)] for axis, phase in entry.items())
         for entry in screen]
    return g, c, h


def spinor_vector_coupling(c, h):
    b = [(c @ x)[16:, :16] for x in h]
    checks = 0
    for r, s in itertools.combinations(range(9), 2):
        sigma = h[r] @ h[s]
        k = -sigma.T[16:, 16:]
        source = sigma[:16, :16]
        for i in range(9):
            # B_i is dual to the K9 source-vector coefficient X_i. The
            # minus vector action here is required by their contraction.
            lhs = k @ b[i] - (-2*b[s] if i == r else 2*b[r] if i == s else 0)
            rhs = b[i] @ source
            if not np.array_equal(lhs, rhs):
                raise AssertionError(f"spinor-vector dual coupling {(r,s,i)}")
            checks += 16 * 16
    mutant = [x.copy() for x in b]
    mutant[0][0, 0] += 1
    sigma = h[0] @ h[1]
    k = -sigma.T[16:, 16:]
    source = sigma[:16, :16]
    if np.array_equal(k @ mutant[0] + 2*mutant[1], mutant[0] @ source):
        raise AssertionError("spinor-vector coupling mutation undetected")
    return b, checks


def k9_fock_sources(t, inverse, dual_column=7):
    columns = json.loads(cd.SOURCE.read_text())["columns"]
    result = []
    for column in columns:
        out = {}
        for triple, a, b, re, im in column:
            aa, sa = t[a]
            bb, sb = t[b]
            sign = sa * sb
            if aa > bb:
                aa, bb, sign = bb, aa, -sign
            if aa >= 16 or bb >= 16:
                raise AssertionError("K9 source not two-radical")
            radical = raw.radial_w2(aa, bb, dual_column)
            for state, active in inverse[44+triple].items():
                coefficient = raw.zmul((sign*re, sign*im), active)
                for target, factor in radical.items():
                    key = (state << 8) | target
                    out[key] = raw.zadd(out.get(key, (0, 0)),
                                        (factor*coefficient[0], factor*coefficient[1]))
        result.append({key: value for key, value in out.items() if value != (0, 0)})
    return result


def odd16_output(alpha, b, x, t):
    out = {}
    for i in range(9):
        for old_d in range(16, 32):
            if not b[i][old_d-16, alpha]:
                continue
            d, sign = t[old_d]
            if d < 16:
                raise AssertionError("external D not active")
            coefficient = cd.zscale(zint(b[i][old_d-16, alpha]), sign)
            for key, value in x[i].items():
                state, radical = key >> 8, key & 255
                step, target = cd.g_act(d-16, state)
                if not step:
                    continue
                target_key = (target << 8) | radical
                z = cd.zscale(raw.zmul(coefficient, value), step)
                out[target_key] = raw.zadd(out.get(target_key, (0, 0)), z)
    return {key: value for key, value in out.items() if value != (0, 0)}


def scalar_n2_source(c, g, h, t, inverse, dual_column=7):
    """The invariant 84-84 contraction in physical H and radical D frames."""
    metric = (c @ g[6])[:16, :16]
    triples = list(itertools.combinations(range(9), 3))
    tensors = {}
    for triple in triples:
        a, b, d = triple
        value = metric @ h[a][:16, :16] @ h[b][:16, :16] @ h[d][:16, :16]
        if not np.array_equal(value.T, -value):
            raise AssertionError("radical Gamma3 is not skew")
        tensors[triple] = value
    checks = 0
    for r, s in itertools.combinations(range(9), 2):
        sigma = h[r] @ h[s]
        k = -sigma.T[:16, :16]
        for triple in triples:
            lhs = k @ tensors[triple] + tensors[triple] @ k.T
            # Coefficient at this fixed physical basis triple receives the
            # transpose of the basis-action matrix, hence the reversed sign.
            for slot, old in enumerate(triple):
                if old not in (r, s):
                    continue
                new = s if old == r else r
                moved = list(triple)
                moved[slot] = new
                if len(set(moved)) != 3:
                    continue
                sign = -1 if sum(moved[i] > moved[j] for i in range(3)
                                 for j in range(i+1, 3)) & 1 else 1
                lhs -= (-2 if old == r else 2) * sign * tensors[tuple(sorted(moved))]
            if not np.array_equal(lhs, np.zeros((16, 16), complex)):
                raise AssertionError(f"scalar K1,N2 Lie invariance {(r,s,triple)}")
            checks += 16 * 16
    out = {}
    terms = 0
    for triple_index, triple in enumerate(triples):
        value = tensors[triple]
        for old_a in range(16):
            for old_b in range(old_a+1, 16):
                if not value[old_a, old_b]:
                    continue
                terms += 1
                a, sa = t[old_a]
                b, sb = t[old_b]
                sign = sa*sb
                if a > b:
                    a, b, sign = b, a, -sign
                coefficient = cd.zscale(zint(value[old_a, old_b]), sign)
                radial = raw.radial_w2(a, b, dual_column)
                for state, active in inverse[44+triple_index].items():
                    z = raw.zmul(coefficient, active)
                    for target, factor in radial.items():
                        key = (state << 8) | target
                        out[key] = raw.zadd(out.get(key, (0, 0)),
                                            (factor*z[0], factor*z[1]))
    if terms != 672:
        raise AssertionError("scalar K1,N2 source support")
    return {key: value for key, value in out.items() if value != (0, 0)}, checks, terms


def scalar_external_bridge(c, h):
    bridge = c[16:, :16]
    checks = 0
    for r, s in itertools.combinations(range(9), 2):
        sigma = h[r] @ h[s]
        if not np.array_equal((-sigma.T[16:, 16:]) @ bridge,
                              bridge @ sigma[:16, :16]):
            raise AssertionError(f"scalar external spinor bridge {(r,s)}")
        checks += 16 * 16
    mutant = bridge.copy()
    first = next((i, j) for i in range(16) for j in range(16) if mutant[i, j])
    mutant[first] = -mutant[first]
    detected = False
    for r, s in itertools.combinations(range(9), 2):
        sigma = h[r] @ h[s]
        detected |= not np.array_equal((-sigma.T[16:, 16:]) @ mutant,
                                       mutant @ sigma[:16, :16])
    if not detected:
        raise AssertionError("external bridge mutation undetected")
    return checks


def scalar_source_odd16_output(alpha, scalar, c, t):
    bridge = c[16:, :16]
    out = {}
    for old_d in range(16, 32):
        if not bridge[old_d-16, alpha]:
            continue
        d, sign = t[old_d]
        if d < 16:
            raise AssertionError("scalar-source external D not active")
        coefficient = sign * int(bridge[old_d-16, alpha])
        for key, value in scalar.items():
            state, radical = key >> 8, key & 255
            step, target = cd.g_act(d-16, state)
            if step:
                target_key = (target << 8) | radical
                z = (coefficient*step*value[0], coefficient*step*value[1])
                out[target_key] = raw.zadd(out.get(target_key, (0, 0)), z)
    return {key: value for key, value in out.items() if value != (0, 0)}


def main():
    for path, digest in ((cd.GAMMA, cd.GAMMA_SHA), (cd.SOURCE, cd.SOURCE_SHA),
                         (cd.SCREEN, cd.SCREEN_SHA), (cd.JOIN, cd.JOIN_SHA),
                         (SOURCE_THEOREM, SOURCE_THEOREM_SHA), (INCOMING, INCOMING_SHA),
                         (K9_COVARIANCE, K9_COVARIANCE_SHA)):
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise AssertionError(f"input drift {path}")
    incoming = json.loads(INCOMING.read_text())
    if (incoming["raw_right_wedge_coefficient_to_b"] != "-99/4" or
            incoming["normalized_incoming_coefficient_to_b"] != "99/4"):
        raise AssertionError("scalar D-left reuse normalization")
    # On even N2, left and raw right exterior insertion have the same wedge
    # sign. The radical D carries the active-Fock parity Pi, and the saved
    # y4-y2 source is physical128/Fock-odd, so left D adds a minus. This is
    # the same net sign as the actual right Q in the pinned incoming receipt.
    g, c, h = frame()
    b, lie_checks = spinor_vector_coupling(c, h)
    bridge_checks = scalar_external_bridge(c, h)
    t = cd.charge_dual()
    _, inverse = cd.read_join()
    x = k9_fock_sources(t, inverse)
    y = odd16_output(0, b, x, t)
    projected = high.project6(y)
    scalar, scalar_lie_checks, scalar_terms = scalar_n2_source(c, g, h, t, inverse)
    second = scalar_source_odd16_output(0, scalar, c, t)
    second_projected = high.project6(second)
    rank2 = long.first_rank_two([projected, second_projected])
    if len(projected) != 64 or len(second_projected) != 64 or rank2 is None:
        raise AssertionError("strict spinor-parent high rank-two gate")
    report = {
        "schema": "strict-spinor-parent-lowtype-first-gate-v1",
        "passed": True,
        "parent": "Pi(S*) tensor C_sigma, L_D(psi)=D^alpha psi_alpha",
        "descent": "{D,Q}=0, so the parity-shifted image is Q-stable",
        "scalar_witness": "psi_alpha=y4(alpha)-y2(alpha), each component scalar-K16 in C_sigma; N2 left insertion equals raw right wedge, then radical D contributes Pi_active=-1 on the physical128/Fock-odd source",
        "scalar_leading_ratio_to_b": "99/4",
        "scalar_D_left_extra_active_parity_sign": -1,
        "odd16_source": "psi_D=sum_i (C Gamma_Hi)_(D,alpha) X_i, alpha=0; each K9 component X_i lies in C_sigma",
        "spinor_vector_dual_lie_entry_checks": lie_checks,
        "external_scalar_spinor_bridge_lie_entry_checks": bridge_checks,
        "one_coefficient_coupling_mutation_detected": True,
        "one_sign_external_bridge_mutation_detected": True,
        "source_k9_covariance_sha256": K9_COVARIANCE_SHA,
        "k9_fock_support_by_screen": [len(v) for v in x],
        "odd16_output_support": len(y),
        "odd16_high_projected_support": len(projected),
        "odd16_high_coordinate_example": [*divmod(min(projected), 256), *projected[min(projected)]],
        "scalar_K1_N2_source_terms": scalar_terms,
        "scalar_K1_N2_source_fock_support": len(scalar),
        "scalar_K1_N2_lie_entry_checks": scalar_lie_checks,
        "second_odd16_high_projected_support": len(second_projected),
        "two_channel_exact_high_rank2_minor": rank2,
        "boundary": "Two exact source channels and scalar unit for the strict parity-shifted spinor image. Intrinsic Fhat lattice and physical quotient require an independent variance/source-membership audit. This is not the old direct 12+44 H-target bridge.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "high_support": [len(projected), len(second_projected)],
                      "rank2": rank2 is not None,
                      "receipt": str(OUT.relative_to(ROOT))}))


if __name__ == "__main__":
    main()
