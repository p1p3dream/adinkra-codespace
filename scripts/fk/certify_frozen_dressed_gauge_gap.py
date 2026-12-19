#!/usr/bin/env python3
"""Check the data for the exact gauge-image and null-boost obstructions."""

import argparse
from collections import Counter
from itertools import combinations
import json
from math import comb
from pathlib import Path

from solve_descendant_prolongations import echelon
from verify_descendant_prolongation_certificate import sha


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("results", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    base = a.results
    geo = base / "physical-dual-typed-first-local-gauge-20261119"
    paths = {
        "initial_metric": geo / "initial-riemann-grade.json",
        "first_geometry": geo / "dual-typed-first-local-kernel-receipt.json",
        "general_extraction": geo / "undressed-gauge-all-weights-20261119.json",
        "strict_extraction": geo / "undressed-superfield-gauge-obstruction.json",
        "null_witnesses": geo / "undressed-gauge-null-cone-20261119.json",
        "translation": base / "physical-fk-unchanged-descendant-prolongation-20261119"
                            / "global-translation-20261119.json",
    }
    data = {k: json.loads(v.read_bytes()) for k,v in paths.items()}
    metric = data["initial_metric"]
    assert metric["columns"] == metric["exact_rank"] == 352
    assert metric["rows"] == 2112
    first = data["first_geometry"]
    assert first["joint_riemann_x2_x5_kernel_dimension"] == 11
    assert first["vertical_kernel_at_first_allowed_order"] == 0
    assert first["complete_exact_integer_hook_checks"] == 31716399
    strict = data["strict_extraction"]["potential_blocks"]
    assert strict == {"A3":{"H":[3],"Psi":[2]},"gravitino":{"H":[4],"Psi":[3]}}
    general = data["general_extraction"]
    assert general["lowest_possible_compatible_A3_and_B_composition_weight"] == 4
    assert general["weight_two_gravitino_and_epsilon_composition_only_trace"]
    assert data["null_witnesses"]["exact_gamma_checks"][
        "gamma_traceless_part_of_literal_null_spinor_gradient_rank"] == 32

    d = data["translation"]
    gamma, bt = d["gamma_columns"],d["translation_i_coefficients"]
    # U = Gamma^0 Gamma^1 on the spin representation. Its adjoint action
    # sends slash(e^0+e^1) to weight +2. The spinor derivative transport
    # from p to t^2 p is the inverse boost in this literal bracket.
    boost = []
    for s in range(32):
        k,x = gamma[1][s]
        dst,y = gamma[0][k]
        assert dst==s
        boost.append(x*y)
    assert Counter(boost)=={1:16,-1:16}
    n = [[bt[i][j][0]+bt[i][j][1] for j in range(32)] for i in range(32)]
    for i in range(32):
        for j in range(32):
            assert n[i][j] == ((1+boost[i]) if i==j else 0)
            assert (2-boost[i]-boost[j])*n[i][j] == 0
    assert len(echelon([{j:c for j,c in enumerate(row) if c} for row in n])) == 16

    # Total scaling weights 1 - boost are 0 on active derivatives and
    # 2 on the sixteen radical directions. The wedge/PBW basis counts
    # the joint weights exactly and the lowest weight piece is nonzero.
    derivative_weight_counts = {2*k:(2**16)*comb(16,k) for k in range(17)}
    assert sum(derivative_weight_counts.values()) == 2**32
    v = [2,-2]+[0]*9
    biv = Counter(sum(pair) for pair in combinations(v,2))
    for r in v[1:]:
        biv[2+r]-=1 # p wedge the ten covectors independent of p
    biv += Counter() # remove the zero count
    assert biv=={-2:9,0:36}
    source_min_weights = {"vector_parameter":-2, "twoform_parameter":-2,
                          "spinor_parameter":-1}
    # For a source shift in the vertical metric+hook kernel, H starts
    # at j=2 and the scale at j+1=3. Strip the target p factor (weight 2).
    h_start, scale_start = 2, 3
    form_gap = min(3+h_start,2+scale_start)-2
    general_spinor_gap = min(2+h_start,1+scale_start)-2
    strict_spinor_gap = min(4+h_start,3+scale_start)-2
    assert (form_gap,general_spinor_gap,strict_spinor_gap)==(3,2,4)
    minimum_input = min(source_min_weights.values())
    assert minimum_input+form_gap>max(biv)
    assert minimum_input+general_spinor_gap>-1
    assert minimum_input+strict_spinor_gap>1
    out = {
        "schema":"11d-frozen-dressed-gauge-image-obstruction-v1",
        "input_sha256":{k:sha(v) for k,v in paths.items()},
        "positive_PBW_augmentation_defect":{"2form":55,"spinor":32},
        "source_vertical_minimum_weights":{"H":h_start,"scale":scale_start},
        "dressing_minimum_PBW_weights":{"2form":form_gap,"general_spinor":general_spinor_gap,
                                       "strict_spinor":strict_spinor_gap},
        "literal_null_bracket_rank":16,
        "D_active_and_radical_total_weights":[0,2],
        "PBW_basis_weights_on_null":derivative_weight_counts,
        "vector_parameter_minimum_weight":source_min_weights["vector_parameter"],
        "twoform_parameter_quotient_weights_on_reduced_null":dict(biv),
        "spinor_parameter_weights_on_reduced_null":{"-1":16,"1":16},
        "missing_lowest_weight_bound_on_full_null_PBW":{
            "2form_gauge":9*2**16,"spinor_gauge":16*2**16},
        "reduced_null_image_upper_bounds_per_PBW_basis_dimension":{
            "2form_gauge":0,"general_spinor_gauge":16,"strict_spinor_gauge":0},
        "scope":"Matched typed source and fixed Riemann/hook block. Null saturation exclusion allows copies of the ordinary parameter representations, including mixed differential dressings. It does not cover other parameter representations or new source fields.",
    }
    a.output.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(out))


if __name__ == "__main__":
    main()
