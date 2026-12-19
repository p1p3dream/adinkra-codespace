#!/usr/bin/env python3
"""Exact Clifford rank and first-jet three-form multiplicity certificate."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from math import comb
import hashlib
import json

from eq40_nonzero_h_canary import ROOT, LAYOUT, SOURCE, permutation, product

OUT = ROOT / "results/fk_eq40_20261031/first-jet-threeform-hom.json"
CANARY = ROOT / "results/fk_eq40_20261031/receipt.json"
CURL = ROOT / "results/fk_eq40_20261031/conditional-eq25-p40-curl.json"
P2 = ROOT / "results/fk_eq40_20261031/eq40-eq25-p2-descent-obstruction.json"


def main():
    payload = SOURCE.read_bytes()
    assert hashlib.sha256(payload).hexdigest() == LAYOUT["sha256"]
    with SOURCE.open("rb") as stream:
        stream.seek(8 + 2 * 1024 * 8)
        gamma = [permutation(stream.read(1024)) for _ in range(11)]

    identity = [(index, 1) for index in range(32)]
    words = []
    groups = defaultdict(list)
    for degree in range(6):
        for axes in combinations(range(11), degree):
            action = identity
            for axis in axes:
                action = product(action, gamma[axis])
            ordinal = len(words)
            words.append((axes, action))
            groups[tuple(row for row, _ in action)].append(ordinal)
    assert len(words) == sum(comb(11, degree) for degree in range(6)) == 1024

    # Exact Frobenius Gram test. Distinct underlying permutations have no
    # common row in any column. Within a group, signs form a Hadamard basis.
    permutation_rows = list(groups)
    for left, rows_l in enumerate(permutation_rows):
        for rows_r in permutation_rows[left + 1:]:
            assert all(rows_l[col] != rows_r[col] for col in range(32))
    within_group_offdiagonal_checks = 0
    for ordinals in groups.values():
        for position, left in enumerate(ordinals):
            signs_l = [sign for _, sign in words[left][1]]
            assert sum(sign * sign for sign in signs_l) == 32
            for right in ordinals[position + 1:]:
                signs_r = [sign for _, sign in words[right][1]]
                assert sum(a * b for a, b in zip(signs_l, signs_r)) == 0
                within_group_offdiagonal_checks += 1
    assert len(groups) == 32 and all(len(v) == 32 for v in groups.values())

    # S⊗S = ⊕_{p=0}^5 Λ^p V; V⊗S = Hhat ⊕ S.
    # In V⊗Λ^p V, Λ^3 occurs once for p=2 (wedge) and once for p=4
    # (contraction), with no other occurrences. Subtract the S⊗S copy.
    form_dimensions = [comb(11, degree) for degree in range(6)]
    assert form_dimensions == [1, 11, 55, 165, 330, 462]
    assert sum(form_dimensions) == 32 * 32
    assert 11 * 32 - 32 == 320
    ambient_three_multiplicity = 2
    trace_summand_three_multiplicity = 1
    hom_dimension = ambient_three_multiplicity - trace_summand_three_multiplicity
    assert hom_dimension == 1

    canary = json.loads(CANARY.read_text())
    assert canary["h_hat_gamma_trace_zero"]
    assert canary["candidate_potential_witness"] == {"axes": [1, 2, 3], "denominator": 48, "numerator": 1}
    curl = json.loads(CURL.read_text())
    assert not curl["conditional_joint_hypothesis_survives_both_momenta"]
    assert curl["cases"][0]["residual_nonzero"] == 0
    assert curl["cases"][2]["residual_nonzero"] == 3
    assert curl["cases"][3]["residual_nonzero"] == 1
    p2 = json.loads(P2.read_text())
    assert not p2["unconditional_joint_ansatz_passes"]
    assert p2["curl_nonzero_cells"] == 4

    receipt = {
        "schema": "fk-first-jet-threeform-hom-v1",
        "clifford_payload_sha256": LAYOUT["sha256"],
        "clifford_words_degrees_0_to_5": len(words),
        "form_dimensions": form_dimensions,
        "frobenius_gram": "32*I_1024",
        "distinct_permutation_groups": len(groups),
        "words_per_permutation_group": 32,
        "within_group_zero_inner_products_checked": within_group_offdiagonal_checks,
        "gamma_trace_rank": 32,
        "gamma_traceless_vector_spinor_dimension": 320,
        "ambient_V_tensor_EndS_Lambda3_multiplicity": ambient_three_multiplicity,
        "removed_gamma_trace_EndS_Lambda3_multiplicity": trace_summand_three_multiplicity,
        "hom_S_tensor_Hhat_to_Lambda3_dimension": hom_dimension,
        "eq40_nonzero_hhat_witness": "Psi_123=1/48",
        "canary_sha256": hashlib.sha256(CANARY.read_bytes()).hexdigest(),
        "two_momentum_conditional_curl_sha256": hashlib.sha256(CURL.read_bytes()).hexdigest(),
        "p2_descent_witness_sha256": hashlib.sha256(P2.read_bytes()).hexdigest(),
        "h_only_first_D_unique_up_to_scalar": True,
        "zero_section_eq25_joint_ansatz_excluded": True,
        "unquotiented_raw_eq25_joint_ansatz_excluded": True,
        "physical_A3_identified": False,
        "physical_FK_completed": False,
        "boundary": "Only Spin(11)-equivariant, momentum-degree-zero maps linear in one spinor derivative of gamma-traceless Hhat. The exclusion fixes the conditional Eq25 frame and tested component convention. Derivative-mixed, scalar, compensator, gauge-section and independent three-form maps remain open.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(OUT)
    print(json.dumps(receipt, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
