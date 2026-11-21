#!/usr/bin/env python3
"""Exact gamma-Clebsch witness for the nonfactorizing 01001 pD^3 symbol."""

from __future__ import annotations

import hashlib
import itertools
import json
import math
import struct
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

INVENTORY = ROOT / "results/direct_splitting_vector_spinor320_first_grade_20261031/receipt.json"
INVENTORY_SHA = "1e73b737ddfa32cf4f2568ff02ef3dc3c19983d868b8b0adfcd8593c24e62f3d"
OUT = ROOT / "results/direct_splitting_vector_spinor320_cubic_symbol_20261031/receipt.json"


def frame():
    g = np.array(struct.unpack_from("<11264h", cd.GAMMA.read_bytes(), 72),
                 dtype=np.int64).reshape(11, 32, 32)
    h = [g[0]]
    h += [g[a] + g[a+5] for a in range(1, 6)]
    h += [g[a-5] - g[a] for a in range(6, 11)]
    eta = [1]*6 + [-1]*5
    lower = [eta[a]*h[a] for a in range(11)]
    c = np.zeros((32, 32), dtype=np.int64)
    for a in range(32):
        c[a, 31-a] = -1 if (a & 21).bit_count() & 1 else 1
    identity = np.eye(32, dtype=np.int64)
    zero = np.zeros((32, 32), dtype=np.int64)
    checks = 0
    for a in range(11):
        for b in range(11):
            expected = 2*eta[a]*identity if a == b else zero
            if not np.array_equal(h[a]@h[b]+h[b]@h[a], expected):
                raise AssertionError("11D orthonormal Clifford frame")
            checks += 1024
    if not np.array_equal(c.T, -c) or not np.array_equal(c@c, -identity):
        raise AssertionError("charge form")
    return h, lower, eta, c, checks


def inversion_sign(seq):
    return -1 if sum(seq[i] > seq[j] for i in range(len(seq))
                     for j in range(i+1, len(seq))) & 1 else 1


def covariance(h, lower, eta, c):
    triples = list(itertools.combinations(range(11), 3))
    a = {triple: c @ lower[triple[0]] @ lower[triple[1]] @ lower[triple[2]]
         for triple in triples}
    b = [c @ h[i] for i in range(11)]
    if any(not np.array_equal(x.T, -x) for x in a.values()):
        raise AssertionError("C Gamma3 antisymmetry")
    if any(not np.array_equal(x.T, x) for x in b):
        raise AssertionError("C Gamma1 symmetry")
    checks = 0
    for r, s in itertools.combinations(range(11), 2):
        sigma = h[r]@h[s]
        k = -sigma.T
        for i in range(11):
            expected = (-2*eta[r]*b[s] if i == r else
                        2*eta[s]*b[r] if i == s else np.zeros((32,32), np.int64))
            if not np.array_equal(k@b[i]+b[i]@k.T, expected):
                raise AssertionError(f"C Gamma1 dual-spinor covariance {(r,s,i)}")
            checks += 1024
        for triple in triples:
            lhs = k@a[triple]+a[triple]@k.T
            rhs = np.zeros((32,32), dtype=np.int64)
            for slot, old in enumerate(triple):
                if old not in (r, s):
                    continue
                new = s if old == r else r
                moved = list(triple)
                moved[slot] = new
                if len(set(moved)) != 3:
                    continue
                sign = inversion_sign(moved)
                coeff = -2*eta[s] if old == r else 2*eta[r]
                rhs += coeff*sign*a[tuple(sorted(moved))]
            if not np.array_equal(lhs, rhs):
                raise AssertionError(f"C Gamma3 dual-spinor covariance {(r,s,triple)}")
            checks += 1024
    return a, b, checks


def nonfactorizing_witness(h, lower, c):
    z = np.zeros(32, dtype=np.int64)
    z[0] = 1
    psi = [np.zeros(32, dtype=np.int64) for _ in range(11)]
    psi[1] = z
    psi[2] = -h[2]@h[1]@z
    gamma_trace = sum((h[a]@psi[a] for a in range(11)), np.zeros(32, dtype=np.int64))
    if np.any(gamma_trace) or np.any(psi[0]):
        raise AssertionError("witness not in gamma-traceless, p-dot-zero 320")
    coeff = {}
    for a in (1, 2):
        for cidx in range(1, 11):
            if cidx == a:
                continue
            a3 = c@lower[a]@lower[0]@lower[cidx]
            b1 = c@h[cidx]@psi[a]
            for i, j, k in itertools.combinations(range(32), 3):
                value = int(a3[i,j]*b1[k] + a3[j,k]*b1[i] - a3[i,k]*b1[j])
                if value:
                    coeff[i,j,k] = coeff.get((i,j,k), 0) + value
    coeff = {key: value for key, value in coeff.items() if value}
    if len(coeff) != 40 or coeff.get((0,7,23)) != 2:
        raise AssertionError("nonfactorizing cubic witness support")
    # Independent six-permutation antisymmetrization of each three-label
    # coefficient. Because C Gamma3 is already skew in the first two labels,
    # the six-term sum must equal twice the cyclic three-term expression.
    antisym_checks = 0
    for triple, expected in coeff.items():
        i, j, k = triple
        total = 0
        for a in (1, 2):
            for cidx in range(1, 11):
                if cidx == a:
                    continue
                a3 = c@lower[a]@lower[0]@lower[cidx]
                b1 = c@h[cidx]@psi[a]
                for perm in itertools.permutations((i,j,k)):
                    total += inversion_sign(perm)*int(a3[perm[0],perm[1]]*b1[perm[2]])
        if total != 2*expected:
            raise AssertionError("independent cubic antisymmetrization")
        antisym_checks += 6*len((1,2))*9
    mutation = [v.copy() for v in psi]
    mutation[2] = -mutation[2]
    if not np.any(sum((h[a]@mutation[a] for a in range(11)),
                      np.zeros(32, dtype=np.int64))):
        raise AssertionError("gamma-trace mutation undetected")
    common = math.gcd(*(abs(v) for v in coeff.values()))
    return coeff, common, antisym_checks


def main():
    if hashlib.sha256(cd.GAMMA.read_bytes()).hexdigest() != cd.GAMMA_SHA or \
            hashlib.sha256(INVENTORY.read_bytes()).hexdigest() != INVENTORY_SHA:
        raise AssertionError("bound gamma/inventory drift")
    inventory = json.loads(INVENTORY.read_text())
    if inventory["one_p_three_D_channels"] != ["00001", "01001"]:
        raise AssertionError("multiplicity-two inventory drift")
    h, lower, eta, c, clifford_checks = frame()
    _, _, covariance_checks = covariance(h, lower, eta, c)
    witness, gcd, antisym_checks = nonfactorizing_witness(h, lower, c)
    report = {
        "schema": "direct-splitting-320-cubic-01001-symbol-v1",
        "passed": True,
        "gamma_sha256": cd.GAMMA_SHA,
        "inventory_sha256": INVENTORY_SHA,
        "operator_symbol": "p_b Psi^(a,delta) sum_c (C Gamma_(a b c))_[ij] (C Gamma^c)_(k,delta) D_[i D_j D_k]",
        "Clifford_entry_checks": clifford_checks,
        "C_Gamma1_Gamma3_full_lie_entry_checks": covariance_checks,
        "witness": "p=e0; Psi_0=0, Psi_1=z, Psi_2=-Gamma_2 Gamma_1 z, z=spinor basis0; gamma trace=0 and p dot Psi=0",
        "witness_exterior_triples": len(witness),
        "witness_max_abs_coefficient": max(map(abs, witness.values())),
        "witness_content_gcd": gcd,
        "witness_first_coordinate": [0, 7, 23, witness[0,7,23]],
        "six_permutation_antisym_term_checks": antisym_checks,
        "gamma_trace_sign_mutation_detected": True,
        "nonfactorization_logic": "The explicit witness is zero under p dot Psi but has nonzero cubic symbol. The complete grade-five pD3 Hom space is 00001 plus 01001, so its surviving component is 01001.",
        "PBW_and_descent": "Super-PBW symmetrization of the nonzero exterior symbol gives a polynomial D operator. Since {D,Q}=0 and p commutes with Q, the parity-shifted operator is Q-equivariant.",
        "boundary": "Exact exterior-symbol Clebsch and nonfactorization gate only. No explicit full null-curve operator, scalar retention, intrinsic odd16 lattice, gauge law or physical quotient is claimed.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "nonfactorizing_support": len(witness),
                      "receipt": str(OUT.relative_to(ROOT))}))


if __name__ == "__main__":
    main()
