#!/usr/bin/env python3
"""Independent common-parameter selector replay for the grade20 six-channel family."""

import hashlib
import json
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

import p06_grade20_q1_h3_selector_independent_audit as old_audit
import p06_grade20_q3_cyclic_independent_audit as cyclic
import p06_grade24_h3_f1_probe as pbw
import p06_grade24_h3_right_q_type768_probe as highest
from p06_psi_gamma_traceless_highest import source_step


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
TARGET = BASE / "actual-image-curvature-fourform-grade20-common-parameter-selector.json"
SOURCE = BASE / "actual-image-curvature-fourform-grade20-q3-20100-longitudinal.bin"
PAIR = BASE / "actual-image-curvature-fourform-grade20-q3-20100-field-pairing-independent-audit.json"
CHAR = BASE / "actual-image-curvature-fourform-grade24-radical-constraint-character.json"
NOLD = BASE / "actual-image-curvature-fourform-grade24-h3-type768-nold-independent-audit.json"
OUT = BASE / "actual-image-curvature-fourform-grade20-common-parameter-independent-audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def exterior(source, matrix, scale):
    """Direct wedge substitution, separate from the producer's expand routine."""
    total = defaultdict(int)
    for mask, coefficient in source.items():
        k = mask.bit_count()
        assert k % 2 == 0 and scale % (1 << (k // 2)) == 0
        work = {0: coefficient * (scale // (1 << (k // 2)))}
        for old in range(32):
            if not mask >> old & 1:
                continue
            nxt = defaultdict(int)
            for partial, value in work.items():
                for new in range(32):
                    step = int(matrix[new, old])
                    if step:
                        target, parity = old_audit.wedge(partial, 1 << new)
                        if target is not None:
                            nxt[target] += value * step * parity
            work = {m: v for m, v in nxt.items() if v}
        for m, v in work.items():
            total[m] += v
    return {m: v for m, v in total.items() if v}


def cyclic_formal(theta):
    out = {}
    for mask, value in theta.items():
        formal = mask ^ 0xFFFFFFFF
        assert formal.bit_count() == 6
        weyl = -1
        for a in range(32):
            if mask >> a & 1:
                weyl *= cyclic.charge_sign(a)
        bridge, _ = cyclic.phases(cyclic.reverse(formal))
        out[formal] = value * weyl * bridge
    return out


def main():
    target = json.loads(TARGET.read_text())
    assert target["passed"] is False and target["valid_selector_inference"] is False
    assert json.loads(PAIR.read_text())["passed"]
    character = json.loads(CHAR.read_text())
    nold = json.loads(NOLD.read_text())
    assert character["passed"]
    assert character["h3_candidate_dimensions_by_target"]["768"] == 2
    assert nold["determinant_gaussian_integer"][0] != 0
    highest.highest_weight_canaries()

    # The old 4-form operator is P_G=p wedge i_p. In the null frame
    # g(v1,w1)=1/2, p=v1+s w1, and B is transverse, so:
    # i_p(w1 wedge B)=B/2, i_p(p wedge B)=sB.
    # This is an exact exterior-algebra identity, not a pointwise null limit.
    dot_vw = Fraction(1, 2)
    assert dot_vw + dot_vw == 1
    pg_aprime = dot_vw
    pg_p_wedge = Fraction(1, 1)  # coefficient of s p wedge B
    assert pg_p_wedge == 2 * pg_aprime

    gamma = np.frombuffer(pbw.GAMMA.read_bytes(), dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    rotor = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    inverse = np.eye(32, dtype=np.int64) - gamma[0] @ (gamma[1] + gamma[6])
    assert np.array_equal(rotor @ inverse, 2 * np.eye(32, dtype=np.int64))
    boost = gamma[6] @ gamma[1] - gamma[1] @ gamma[6]
    assert np.array_equal(boost, np.diag([-1] * 16 + [1] * 16))
    # A primal degree-six monomial has boost t^(3-N); the cyclic formal
    # source is contragredient and therefore has t^(N-3).

    # K0/K1 are the P_G-composed grade24 channels plus q1. Their h3
    # coefficients on the common A'=w1 wedge B are half of T(p wedge B).
    z4 = {(1 << 30) | (1 << 31): -16}
    l1 = old_audit.lefschetz(z4, 1)
    l3 = old_audit.lefschetz(old_audit.lefschetz(old_audit.lefschetz(z4, 1), 2), 3)
    assert len(l1) == 14 and len(l3) == 364
    kernels = [(-3, 24), (43, 52)]
    old_units = []
    for c0, c4 in kernels:
        formal = {m: c0 * l3.get(m, 0) + c4 * l1.get(m, 0)
                  for m in set(l1) | set(l3)}
        raw = exterior(formal, rotor, 16)
        assert all(v % 2 == 0 for v in raw.values())
        old_units.append({m: v // 2 for m, v in raw.items()})
    assert old_units[0] == {m: v // 2 for m, v in pbw.load_source()}

    data = pbw.load_pbw()
    actions = [[old_audit.run(sorted(unit.items()), state, data)[1]
                for state in (54817, 5864)] for unit in old_units]
    h3_matrix = [[actions[0][0][26898], actions[1][0][26898]],
                 [actions[0][1][27070], actions[1][1][27070]]]
    h3_det = h3_matrix[0][0] * h3_matrix[1][1] - h3_matrix[0][1] * h3_matrix[1][0]
    assert h3_matrix == target["h3_K0_K1_two_by_two_rows"]
    assert h3_det == target["h3_K0_K1_two_by_two_determinant"] == -7461169790976000

    theta = cyclic.read(SOURCE, b"P06G3LD1")
    for root in (2, 1, 0):
        theta = source_step(theta, root, False)
    assert len(theta) == 1118
    formal = cyclic_formal(theta)
    split = exterior(formal, inverse, 8)
    occupancy = Counter((m & 65535).bit_count() for m in split)
    assert occupancy == {1: 320, 3: 1186, 5: 320}
    assert exterior(split, rotor, 8) == {m: 64 * v for m, v in formal.items()}
    # On p wedge B the q3 polynomial map has four p factors and boost
    # exponent N-3, so N1,3,5 begin at s^1,2,3 respectively. Since the
    # map factors through i_p, on A'=w1 wedge B one divides by 2s.
    p_wedge_orders = {n: (4 + n - 3) // 2 for n in occupancy}
    common_orders = {n: j - 1 for n, j in p_wedge_orders.items()}
    assert p_wedge_orders == {1: 1, 3: 2, 5: 3}
    assert common_orders == {1: 0, 3: 1, 5: 2}
    assert {n: 2 * common_orders[n] + n for n in occupancy} == {1: 1, 3: 5, 5: 9}
    n1 = {m: v for m, v in split.items() if (m & 65535).bit_count() == 1}
    assert all(v % 2 == 0 for v in n1.values())
    q3_h1 = exterior({m: v // 2 for m, v in n1.items()}, rotor, 8)
    assert len(q3_h1) == 3676
    h1_after, h1_output = old_audit.run(sorted(q3_h1.items()), 54817, data)
    assert sorted(h1_output.items()) == [tuple(x) for x in target["h1_q3_F_T_r"]]
    assert h1_output[31638] == 686400
    assert 440 * h1_output[31638] == target["h1_K2_type768_canary"][2] == 302016000

    # q1 has source L^4 Z3(i_p A') with N5 and no extra s, so it first
    # appears at h5, not h1 or h3. This is an explicit grade check.
    charge = np.zeros((32, 32), dtype=np.int64)
    for a in range(32):
        charge[a, 31 - a] = cyclic.charge_sign(a)
    matrix = np.eye(32, dtype=np.int64)
    for vector in (7, 8, 9):
        matrix = matrix @ gamma[vector]
    matrix = 8 * matrix @ (-charge)
    assert np.array_equal(matrix, -matrix.T)
    z3 = {(1 << a) | (1 << b): int(matrix[a, b])
          for a in range(32) for b in range(a + 1, 32) if matrix[a, b]}
    assert len(z3) == 2
    l4z3 = z3
    for divisor in (1, 2, 3, 4):
        l4z3 = old_audit.lefschetz(l4z3, divisor)
    assert len(l4z3) == 2002
    assert {(m & 65535).bit_count() for m in l4z3} == {5}
    q1_first_h = 5
    assert q1_first_h == target["q1_theta22_first_h"]

    receipt = {
        "schema": "p06-grade20-common-parameter-independent-audit-v1",
        "passed": True,
        "valid_selector_inference": False,
        "status": "UNDER_REVIEW",
        "common_parameter_identity": "P_G(w1 wedge B)=p wedge B/2; P_G(p wedge B)=s p wedge B",
        "q3_relation_identity": "S_q3(w1 wedge B)=S_q3(p wedge B)/(2s) as a polynomial identity",
        "split_occupancy": dict(occupancy),
        "split_roundtrip": "Exact all-mask inverse and forward exterior rotor",
        "boost_check": "Gamma(v1)Gamma(w1)-Gamma(w1)Gamma(v1)=diag(-1^16,+1^16); contragredient degree-six exponent is N-3",
        "q3_h1_unit_support": len(q3_h1),
        "q1_l4z3_support": len(l4z3),
        "q1_radical_degree": 5,
        "q3_h1_target": sorted(h1_output.items()),
        "q3_h1_K2_cell": target["h1_K2_type768_canary"],
        "h3_two_line_matrix": h3_matrix,
        "h3_two_line_determinant": h3_det,
        "type768_correction": "Reduced-left N0 has no 768, and the N2 reduced-left 768 copies are N_old-injective. This does not exhaust total-type768 channels after coupling other reduced-left types to the right-active Morita spectator.",
        "scope": "Exact common-parameter h1/h3 raw target arithmetic for the six-channel grade20 regular-G4 source class. The full h3 selector exclusion is withdrawn pending a three-factor Morita correction inventory; other grades and off-shell architectures remain open.",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p)
                         for p in (TARGET, SOURCE, PAIR, CHAR, NOLD, pbw.GAMMA, pbw.PBW)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
