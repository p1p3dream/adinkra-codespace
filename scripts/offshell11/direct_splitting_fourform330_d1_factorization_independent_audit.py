#!/usr/bin/env python3
"""Independent all-330 gamma/PBW audit of the first-D divergence identity."""

from __future__ import annotations

import hashlib
import itertools
import json
import struct
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
DIR = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PRIMARY = DIR / "factorization.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
OUT = DIR / "factorization_independent_audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    primary = json.loads(PRIMARY.read_text())
    assert primary["passed"]
    raw = GAMMA.read_bytes()
    assert raw[:8] == b"SQPGATE1"
    gamma = np.array(struct.unpack_from("<11264h", raw, 72), dtype=np.int64).reshape(11, 32, 32)
    c = np.zeros((32, 32), dtype=np.int64)
    for i in range(32):
        c[i, 31-i] = -1 if (i & 21).bit_count() & 1 else 1
    # {D_i,D_j}=2 G_ij(p), with G symmetric. This fixes the Wick subtraction
    # W(D_i wedge D_j)=D_i D_j-G_ij for i<j.
    metric = [c @ gamma[a] for a in range(11)]
    assert all(np.array_equal(g, g.T) for g in metric)
    charge_dual = c @ (gamma[1] + gamma[6])
    assert all(np.count_nonzero(charge_dual[:, j]) == 1 for j in range(32))
    assert all(np.count_nonzero(charge_dual[i, :]) == 1 for i in range(32))
    assert np.all(np.abs(charge_dual[charge_dual != 0]) == 1)
    checks = 0
    witness = None
    for form in itertools.combinations(range(11), 4):
        # The archived coordinate gamma frame is split, not orthogonal:
        # gamma[1] and gamma[6] have a metric contraction. Use the genuine
        # exterior Gamma_[abcd], not a naive ordered product.
        numerator = np.zeros((32, 32), dtype=np.int64)
        for permutation in itertools.permutations(form):
            sign = -1 if sum(permutation[i] > permutation[j] for i in range(4)
                             for j in range(i+1, 4)) & 1 else 1
            product = np.eye(32, dtype=np.int64)
            for axis in permutation:
                product = product @ gamma[axis]
            numerator += sign * product
        # Use the 24-scaled exterior gamma. The null-frame metric can make
        # individual normalized entries half-integral, irrelevant to skew.
        b = c @ numerator
        assert np.array_equal(b, -b.T), form
        for a in range(32):
            assert b[a, a] == 0
            for d in range(a+1, 32):
                # Ordered divergence coefficient after antisymmetrizing D.
                ordered = int(b[a, d] - b[d, a])
                upper_wedge = int(b[a, d])
                assert ordered == 2 * upper_wedge
                checks += 1
                if witness is None and ordered:
                    witness = [list(form), a, d, upper_wedge, ordered]
        for g in metric:
            assert int(np.sum(b * g)) == 0
    assert checks == 330 * 496 and witness is not None
    selected = tuple(witness[0])
    product = np.eye(32, dtype=np.int64)
    for axis in selected:
        product = product @ gamma[axis]
    transported = charge_dual @ (c @ product) @ charge_dual.T
    assert np.array_equal(transported, -transported.T)
    assert all(np.array_equal(charge_dual @ g @ charge_dual.T,
                              (charge_dual @ g @ charge_dual.T).T) for g in metric)
    # A symmetric mutation is invisible to the exterior L map but produces
    # a nonzero anticommutator in the ordered D divergence.
    chosen = next((a, d, int(metric[0][a, d])) for a in range(32)
                  for d in range(a+1, 32) if metric[0][a, d])
    assert 2 * chosen[2] != 0
    report = {
        "schema": "strict-fourform330-d1-factorization-independent-audit-v1",
        "passed": True,
        "bindings": {str(p.relative_to(ROOT)): sha(p) for p in (PRIMARY, GAMMA)},
        "all_330_gamma4_skew_checked": True,
        "all_11_clifford_momentum_metrics_symmetric": True,
        "signed_charge_dual_T_both_spinor_slots_canary": True,
        "ordered_spinor_pair_coefficients_checked": checks,
        "nonzero_wedge_witness_form_a_b_24B_48B": witness,
        "symmetric_mutation_offdiag_metric_i_j_g_2g": [*chosen, 2 * chosen[2]],
        "identity": "For B_ij=(C Gamma4)_ij skew and T_i=B_ij D_j A, sum_i D_i T_i=sum_(i<j) B_ij(D_iD_j-D_jD_i) A=2 sum_(i<j) B_ij W(D_i wedge D_j) A. The momentum anticommutator cancels identically, since B is skew and G_ij(p) symmetric.",
        "consequence": "For the exact spinor32 first-D constraint T=0 tied to the same B, L330(A)=0 over the polynomial momentum ring. Therefore Fhat L330(A)=0, independent of old C_sigma membership, null specialization, and scalar lattice normalization.",
        "scope": "Factor 2 uses the upper-pair normalization of L330. An all-ordered Einstein sum convention gives factor 1; either way ker T lies in ker L330. Other projected D constraints, mixed parent maps, and changed L operators are not excluded.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "checks": checks, "witness": witness}))


if __name__ == "__main__":
    main()
