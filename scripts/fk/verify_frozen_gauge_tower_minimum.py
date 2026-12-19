#!/usr/bin/env python3
"""Exact coefficient controls for the minimum regular ordinary gauge extension."""

from certify_trace_compensated_minimum_metric_completion import b5dim
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
import argparse
import hashlib
import json

ROOT = Path(__file__).resolve().parents[2]
R = ROOT / "results/fk_eq40_20261031"
CL = R / "physical-fk-pure-primitive-source-20261119/null-clifford-section-complete-fixture.json"
OLD = R / "physical-dual-typed-first-local-gauge-20261119/undressed-gauge-all-weights-20261119.json"
AXES = tuple(range(11))
SPINS = tuple(range(32))


def add(col, key, value):
    value += col.get(key, 0)
    if value:
        col[key] = value
    else:
        col.pop(key, None)


def exterior(pairs, a):
    if a in pairs:
        return None, 0
    return tuple(sorted((*pairs, a))), (-1)**sum(i < a for i in pairs)


def wedge_square(word):
    z = {}
    for a, b in product(AXES, repeat=2):
        v, s = exterior(word, a)
        if s:
            w, t = exterior(v, b)
            if t:
                add(z, (tuple(sorted((a, b))), w), s*t)
    return z


def extension():
    forms = {n: list(combinations(AXES, n)) for n in range(5)}
    z_labels = ("vector_axis", "spinor")

    def wedge_column(word):
        z = []
        for a in AXES:
            out, sign = exterior(word, a)
            if sign:
                z.append([out, [a], sign])
        return z

    def check_composition(left, right):
        for col in right:
            z = {}
            for mid, p, u in col:
                for out, q, v in left[tuple(mid)]:
                    add(z, (tuple(out), tuple(sorted(p + q))), u*v)
            assert not z

    K = [wedge_column(x) for x in forms[2]]
    d2 = [wedge_column(x) for x in forms[1]]
    d3 = [wedge_column(x) for x in forms[0]]
    F = [wedge_column(x) for x in forms[3]]
    dpsi = [[[(a, s), [a], 1] for a in AXES] for s in SPINS]
    rq = {}
    for a, s in product(AXES, SPINS):
        rq[(a, s)] = [[(*out, s), [b], sign] for out, (b,), sign in wedge_column((a,))]
    check_composition(dict(zip(forms[3], F, strict=True)), K)
    check_composition(dict(zip(forms[2], K, strict=True)), d2)
    check_composition(dict(zip(forms[1], d2, strict=True)), d3)
    check_composition(rq, dpsi)
    assert all(d2)  # Identity lift into a free two-form would fail each of these.
    return {
        "schema": "11d-ordinary-gauge-tower-minimum-197-source-columns-v1",
        "block_scope": "Append to old potentials and ordinary curvature only; old vector gauge is unchanged and zero on both new source blocks.",
        "polynomial_entry_layout": ["output_label", "sorted_momentum_monomial", "integer_coefficient"],
        "added_even_threeform_basis": forms[3],
        "added_odd_spinor_basis": SPINS,
        "A3_on_even_threeform": "identity",
        "psi_output_label": z_labels,
        "psi_on_odd_spinor": dpsi,
        "G4_on_even_threeform": F,
        "all_other_appended_ordinary_curvature_blocks": "zero",
        "K_B_to_added_even_threeform": K,
        "K_epsilon_to_added_odd_spinor": "identity",
        "d2_to_B": d2,
        "d3_to_lambda": d3,
    }


def check():
    cl = json.loads(CL.read_text())
    old = json.loads(OLD.read_text())
    assert old["weight_two_gravitino_and_epsilon_composition_only_trace"]
    assert old["ordinary_gravitino_gradient_gamma_traceless_projection_rank"] == 32
    gamma = cl["gamma_columns"]
    c = {target: (source, sign)
         for source, (target, sign) in enumerate(cl["C_inverse_columns"])}
    assert len(c) == 32

    def g(a, s, lower=False):
        t, coeff = gamma[a][s]
        return t, -coeff if lower and a == 0 else coeff

    def proj(a, s):
        # 11 times the gamma-traceless projection, with a lower vector index.
        z = {(a, s): 11}
        t, d = g(a, s)
        for b in AXES:
            u, e = g(b, t, True)
            add(z, (b, u), -d*e)
        return z

    # Unique first-derivative vector gauge entrance, with lower vector index.
    # The pinned charge bilinear C Gamma_a is symmetric.
    bilinear = []
    for a in AXES:
        M = {}
        for s in SPINS:
            t, d = g(a, s, True)
            u, e = c[t]
            M[u, s] = d*e
        assert M == {(s, t): val for (t, s), val in M.items()}
        bilinear.append(M)

    def lead(i, j, s):
        # Coefficient of D_i D_j in the composition after reducing mod p.
        z = {}
        for a, M in enumerate(bilinear):
            for u, v, sg in ((i, j, 1), (j, i, -1)):
                h = M.get((v, s), 0)
                if h:
                    for k, y in proj(a, u).items():
                        add(z, k, sg*h*y)
        return z

    # A nonzero exterior coefficient precludes a pure central-momentum
    # operator. Check the full exterior block, not just the first witness.
    count = 0
    witness = None
    for (i, j), s in product(combinations(SPINS, 2), SPINS):
        z = lead(i, j, s)
        tr = {}
        for (a, u), y in z.items():
            v, d = g(a, u)
            add(tr, v, d*y)
        assert not tr
        count += len(z)
        if z and witness is None:
            label = min(z)
            witness = {"D_pair": [i, j], "epsilon": s, "output": label,
                       "coefficient_for_11_times_projection": z[label]}
    assert count and witness

    fundamentals = [tuple([2]*j + [0]*(5-j)) for j in range(1, 5)] + [(1,)*5]
    dims = list(map(b5dim, fundamentals))
    assert dims == [11, 55, 165, 330, 32]
    pair_dims = [b5dim(tuple(a+b for a,b in zip(fundamentals[i], fundamentals[j])))
                 for i,j in combinations_with_replacement(range(5), 2)]
    assert min(pair_dims) == 65

    # Check both form gauge-for-gauge compositions, the new three-form
    # curvature on its gauge parameters, and the added spinor gradient.
    all_forms = [list(combinations(AXES, n)) for n in range(5)]
    for n in range(3):
        assert all(not wedge_square(x) for x in all_forms[n])
    assert len(all_forms[3]) == 165
    cols = extension()
    # On the factored source J, the universal p-linear four-form is wedge
    # by p. Each such entry and each charge contributes a unique PBW cell.
    degree_one_descendant = set()
    for i, col in zip(cols["added_even_threeform_basis"], cols["G4_on_even_threeform"], strict=True):
        for out, (a,), sign in col:
            for derivative, (charge, csign) in enumerate(cl["C_inverse_columns"]):
                degree_one_descendant.add((tuple(i), tuple(out), a, charge, derivative, sign*csign))
    assert len(degree_one_descendant) == 1320*32
    sample_derivative, sample_sign = cl["C_inverse_columns"][0]
    assert ((1,2,3), (0,1,2,3), 0, sample_derivative, 0, sample_sign) in degree_one_descendant

    return {
        "schema": "11d-regular-ordinary-gauge-extension-minimum-v1",
        "scope": "Ordinary source gauge lift with specified unmodified source tower, unchanged old extraction, Lorentz-equivariant regular polynomial PBW maps and a finite free added source; not the unchanged descendant.",
        "input_sha256": {str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest()
                         for p in (CL, OLD)},
        "minimum_free_components_for_exact_ordinary_K_in_changed_category": 197,
        "mandatory_algebraic_three_form_head_components": 165,
        "B5_fundamental_dimensions": dims,
        "smallest_dimension_of_two_fundamental_weights": min(pair_dims),
        "undercapacity_exterior_vector_composition_nonzero_coefficients": count,
        "undercapacity_exterior_vector_input_slots_checked": 496*32,
        "undercapacity_exterior_vector_composition_witness": witness,
        "ordinary_target_two_stage_form_tower_dimensions": [1, 11, 55],
        "appended_A3_columns": len(all_forms[3]),
        "exact_wedge_square_polynomial_source_columns": [1, 11, 55],
        "exact_added_spinor_gradient_curl_columns": 32,
        "threeform_curvature_coefficient_records": sum(map(len, cols["G4_on_even_threeform"])),
        "twoform_parameter_lift_coefficient_records": sum(map(len, cols["K_B_to_added_even_threeform"])),
        "universal_descendant_obstruction_on_factored_source": {
            "left_p_linear_nonzero_coefficient_records": len(degree_one_descendant),
            "right_minimum_p_order": 2,
            "sample_input_form": [1,2,3],
            "sample_output_form": [0,1,2,3],
            "sample_momentum_axis": 0,
            "sample_charge_row": sample_derivative,
            "sample_PBW_derivative": 0,
            "sample_integer_coefficient": sample_sign,
        },
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output", type=Path)
    ap.add_argument("--operator", type=Path)
    args = ap.parse_args()
    content = json.dumps(check(), indent=2, sort_keys=True) + "\n"
    if args.output:
        args.output.write_text(content)
    else:
        print(content, end="")
    if args.operator:
        args.operator.write_text(json.dumps(extension(), separators=(",", ":")) + "\n")
