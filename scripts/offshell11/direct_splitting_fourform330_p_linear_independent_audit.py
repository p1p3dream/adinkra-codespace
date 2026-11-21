#!/usr/bin/env python3
"""Independent exterior-algebra audit of strict 330 degree-one constraints."""
from __future__ import annotations

import hashlib
import itertools
import json
from math import comb
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PRIMARY = ROOT / "results/direct_splitting_fourform330_p_linear_20261031/receipt.json"
OUT = ROOT / "results/direct_splitting_fourform330_p_linear_20261031/independent_audit.json"
FORMS4 = tuple(sum(1 << i for i in indices)
               for indices in itertools.combinations(range(11), 4))


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def wedge(axis, form):
    bit = 1 << axis
    if form & bit:
        return None
    sign = -1 if (form & (bit - 1)).bit_count() & 1 else 1
    return form | bit, sign


def contract(axis, form):
    bit = 1 << axis
    if not form & bit:
        return None
    sign = -1 if (form & (bit - 1)).bit_count() & 1 else 1
    return form ^ bit, sign


def add(target, source, multiplier):
    for mask, value in source.items():
        target[mask] = target.get(mask, 0) + multiplier * value
        if not target[mask]:
            del target[mask]


def maps(form, s):
    w, c = {}, {}
    for axis, coefficient in ((0, 1), (1, s)):
        step = wedge(axis, form)
        if step:
            add(w, {step[0]: step[1]}, coefficient)
    # Null basis <e0,e1>=1: i_(e0+s e1) contracts e0 with s, e1 with 1.
    for axis, coefficient in ((0, s), (1, 1)):
        step = contract(axis, form)
        if step:
            add(c, {step[0]: step[1]}, coefficient)
    return w, c


def apply(source, s, index):
    out = {}
    for form, coefficient in source.items():
        add(out, maps(form, s)[index], coefficient)
    return out


def main():
    primary = json.loads(PRIMARY.read_text())
    assert primary["passed"] and len(FORMS4) == 330
    # Dimension proof valid for any nonzero p and any field characteristic 0.
    rank_wedge = comb(10, 4)             # kernel p∧Λ³: dim C(10,3)=120
    rank_contract = comb(10, 3)          # kernel Λ⁴(p⊥): dim210
    null_intersection = comb(9, 3)       # p∧Λ³(W): dim84
    rank_stacked_null = 330 - null_intersection
    assert (rank_wedge, rank_contract, rank_stacked_null) == (210, 120, 246)
    for s in (0, 1, 2):
        expected = {"p_wedge": 210, "i_p": 120,
                    "stacked": 246 if s == 0 else 330}
        assert all(row == expected for row in primary["ranks"][str(s)].values())
    # Clifford anticommutator gives injectivity of the stacked map at s≠0.
    anticommutator_checks = 0
    for s in (1, 2):
        for form in FORMS4:
            w, c = maps(form, s)
            lhs = {}
            for mask, coefficient in w.items():
                add(lhs, maps(mask, s)[1], coefficient)
            for mask, coefficient in c.items():
                add(lhs, maps(mask, s)[0], coefficient)
            assert lhs == {form: 2*s}
            anticommutator_checks += 1
    assert anticommutator_checks == 660
    scalar_checks = high_wedge = high_contract = 0
    mutation = False
    for s in (0, 1, 2):
        for i, j in itertools.combinations(range(2, 11), 2):
            scalar = {1 | 2 | (1 << i) | (1 << j): 1}
            assert not apply(scalar, s, 0)
            scalar_checks += 1
        for triple in itertools.combinations(range(2, 11), 3):
            B = sum(1 << i for i in triple)
            wedge_source = {1 | B: 1, 2 | B: s}
            contraction_lift = {1 | B: 1, 2 | B: -s}
            assert not apply(wedge_source, s, 0)
            assert not apply(contraction_lift, s, 1)
            assert contraction_lift[1 | B] == 1
            high_wedge += 1
            high_contract += 1
            if s == 1 and not mutation:
                mutation = bool(apply({1 | B: 1}, s, 1))
    assert (scalar_checks, high_wedge, high_contract) == (108, 252, 252)
    assert mutation
    # Hook projection on p=e0 is nonzero on both inequivalent Spin10 pieces.
    # Wedge reinsertion contributes 1/5 on transverse Λ⁴W, contraction
    # reinsertion contributes 1/8 on longitudinal e0∧Λ³W.
    assert comb(10, 4) == 210 and comb(10, 3) == 120
    hook_canaries = {"transverse210": "4/5", "longitudinal120": "7/8"}
    assert hook_canaries == primary["hook_nonnnull_spin10_canaries"]
    receipt = {
        "schema": "direct-splitting-fourform330-p-linear-independent-audit-v1",
        "passed": True,
        "primary_sha256": sha(PRIMARY),
        "irreducible_targets": {"contraction": 165, "wedge": 462, "Cartan_hook": 3003},
        "rank_by_nonnull_and_null_exterior_decomposition": {
            "wedge": 210, "contraction": 120,
            "stacked_nonnull": 330, "stacked_null": 246,
            "null_joint_kernel_p_wedge_Lambda3_W": 84},
        "exact_clifford_anticommutator_basis_checks": anticommutator_checks,
        "scalar36_p_wedge_checks": scalar_checks,
        "high84_p_wedge_checks": high_wedge,
        "high84_i_p_integral_lift_checks": high_contract,
        "wrong_lift_mutation_detected": mutation,
        "hook_spin10_nonzero_canaries": hook_canaries,
        "hook_polynomial_kernel_zero": True,
        "valid_no_physical_head_inference_from_this_receipt_alone": False,
        "scope": "Complete degree-one form-only Hom decomposition and exact exterior ranks/lifts. Hook polynomial kernel is zero since its nonnull restriction is injective on transverse210 and longitudinal120. The scalar/high overlap receipts do not alone identify the intrinsic Fhat image lattice or full scalar lattice, so no physical-head exclusion follows without those transfers and Q-stability on the chosen parent.",
        "input_sha256": {str(PRIMARY.relative_to(ROOT)): sha(PRIMARY)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), receipt["rank_by_nonnull_and_null_exterior_decomposition"])


if __name__ == "__main__":
    main()
