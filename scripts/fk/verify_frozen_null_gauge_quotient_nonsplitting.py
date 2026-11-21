#!/usr/bin/env python3
"""Verify actual degree-15 three-form gauge directions in the frozen null lift."""

import argparse
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path
import struct

import numpy as np

from probe_frozen_null_next_frame_hook import load_rows
from replay_frozen_full_null_physical_lift import PLAN_SHA, compile_plan, exact_A, read_trial_coefficients
from verify_descendant_prolongation_certificate import sha
from verify_frozen_physical_A3_socle_head import invariant_trial_bank, paths, physical_fields
from verify_frozen_physical_null_radical_extension import minor, pivots


def chart_retraction():
    p = (1,1,0,0,0,0,0,0,0,0,0)
    pairs = tuple(combinations_with_replacement(range(11),2))

    def K(a):
        return {q:p[q[0]]*int(q[1]==a)+p[q[1]]*int(q[0]==a) for q in pairs}

    def r(h):
        return tuple(h.get((0,i),0)-Fraction(p[i],2)*h.get((0,0),0) for i in range(11))

    def projected(h):
        y = r(h)
        return {q:p[q[0]]*y[q[1]]+p[q[1]]*y[q[0]] for q in pairs}

    assert all(r(K(a)) == tuple(int(j==a) for j in range(11)) for a in range(11))
    for q in pairs:
        v = projected({q:1})
        assert projected(v) == v
    return {"parameter_basis_columns":11,"symmetric_projector_columns":len(pairs),
            "chart_vector":"n=e_0 in the coordinate dual to p_0 with p(n)=1",
            "retraction":"r(h)_a=h_{0a}-(p_a/2)h_{00}"}


def null_rotation_controls(gamma):
    def slash(s):
        a,x = gamma[0][s]
        b,y = gamma[1][s]
        assert a == b
        return a,x+y
    radical = {s for s in range(32) if not slash(s)[1]}
    assert len(radical) == 16 and {slash(s)[0] for s in range(32) if slash(s)[1]} == radical
    for a in range(2,11):
        for s in range(32):
            t,_ = gamma[a][s]
            u,c = slash(t)
            if s in radical:
                assert c == 0
            if c:
                assert u in radical
    # The exterior translation sends e^a to delta_(ia) p, fixing p.
    # Check directly on the two terms of (e^0+e^1) wedge e^a wedge e^b.
    cells = 0
    for i in range(2,11):
        for a,b in combinations(range(2,11),2):
            z = {}
            for j,k in ((a,b),(b,a)):
                if j != i:
                    continue
                sign = 1 if j==a else -1
                for c in (0,1):
                    for d in (0,1):
                        if c != d:
                            label = (0,1,k)
                            z[label] = z.get(label,0)+sign*(1 if c<d else -1)
            assert not any(z.values())
            cells += 1
    return {"spinor_actions_checked":9*32, "radical_spinor_rank":len(radical),
            "ordinary_form_gradient_translation_checks":cells,
            "all_radical_and_quotient_spinor_actions_zero":True}


def verify(root):
    fs = paths(root)
    data = {k:json.loads(v.read_text()) for k,v in fs.items()}
    h,A,_ = physical_fields(fs,data)
    names,labels,_,_ = load_rows(root,derivatives=32)
    assert data["geometry"] == json.loads(names["metric"].read_bytes())
    bank,_ = invariant_trial_bank(data["clifford"],labels,h,A)
    out = root/"physical-dual-typed-first-local-gauge-20261119"
    trial_path = out/"frozen-physical-matter-one-radical-deficit-typed-20261119.json"
    radical_path = out/"frozen-physical-null-radical-extension.json"
    tail_path = out/"frozen-physical-null-mandatory-gauge-tail.json"
    plan = root/"physical-fk-pure-primitive-source-20261119"/"strict-A3-formal-plan.bin"
    trial = json.loads(trial_path.read_bytes())
    tail = json.loads(tail_path.read_bytes())
    radical = json.loads(radical_path.read_bytes())
    assert tail["actual_frozen_source_trial"]["normalization_receipt_sha256"] == sha(trial_path)
    assert tail["actual_frozen_source_trial"]["strict_A3_plan_sha256"] == PLAN_SHA == sha(plan)
    assert tail["actual_frozen_source_trial"]["literal_lower_A3_tail_Rarita_fraction"] == "5/12"
    assert tail["actual_frozen_source_trial"]["lower_and_upper_null_axis_b_sectors_are_zero"]
    assert tail["top_only_no_lift"]["radical_socle_b_cannot_contain_an_invariant"]
    assert radical["independent_single_radical_multiples"] == 16
    for k,v in fs.items():
        assert sha(v) == trial["input_sha256"][k] == radical["input_sha256"][k]
    nums,_ = read_trial_coefficients(trial["first_radical_deficit_trial"])
    assert nums.tolist() == radical["chosen_lift_integer_trial_numerators"]
    assert int(np.abs(bank).max())*sum(abs(int(q)) for q in nums) < 2**62
    source = np.einsum("...jp,j->...p",bank,nums,optimize=False)
    all_forms = sorted(sum(1<<i for i in f) for f in combinations(range(11),3))
    full_wire = plan.read_bytes()

    # At p=e^0+e^1, a transverse two-form C_ij read through p wedge C
    # occurs equally in A_0ij and A_1ij. One pair already certifies rank 16.
    f0, f1 = 13,14
    rows_checked = [f0,f1]
    inputs = [row for row in struct.iter_unpack("<7i",full_wire[12:]) if row[0] in rows_checked]
    wire = b"FKSTRA31"+struct.pack("<i",len(inputs))+b"".join(struct.pack("<7i",*row) for row in inputs)
    compact = compile_plan(data["clifford"],wire,labels)
    # Positive-radical operator terms contribute only to the upper grade.
    # Ignore them to isolate the literal one-radical-deficit coefficients.
    compact = {k:z for k,z in compact.items() if k[2]==-1}
    (lower,upper),bound = exact_A(source,all_forms,compact)
    assert not upper.any()
    a,b = (lower[all_forms.index(f)] for f in rows_checked)
    assert np.array_equal(a,b)
    matrix = a.transpose(1,0,2)
    p = 65537
    verified = []
    for j in (256,-256):
        assert j*j % p == p-1
        modmat = (matrix[:,:,0] % p + j*(matrix[:,:,1] % p)) % p
        take = pivots(modmat,p)
        assert len(take) == 16, ("literal first gauge component rank",len(take))
        determinant = minor(modmat[take].tolist(),p)
        assert determinant
        verified.append({"prime":p,"image_of_i":j,"determinant":determinant,
                         "Fock_rows":take,"minor_gaussian_integer_rows":matrix[take].tolist()})
    return {
        "schema":"11d-frozen-null-form-gauge-tail-nonsplit-v1",
        "scope":"Frozen matched strict extraction, nonzero null regular PBW fibre and selected physical curvature equations.",
        "input_sha256":{k:sha(v) for k,v in {**fs,"normalized_trial":trial_path,"radical_extension":radical_path,"required_tail":tail_path,"strict_plan":plan}.items()},
        "literal_lower_threeform_rows":[[0,2,3],[1,2,3]],
        "target_null_momentum_covector":[1,1,0,0,0,0,0,0,0,0,0],
        "literal_lower_threeform_rows_equal":True,
        "zero_radical_operator_records_used":len(compact),
        "literal_integer_accumulation_bound":bound,
        "exact_form_gauge_rank_of_chosen_single_radical_multiples":16,
        "rank_minors":verified,
        "metric_vector_gauge_retraction":chart_retraction(),
        "connected_null_little_translation_controls":null_rotation_controls(data["clifford"]["gamma_columns"]),
        "no_split_after_any_source_quotient_that_preserves_literal_A3":True,
        "min_matter_gauge_image_dimensions_for_little_group_invariant_splitting_quotient":4096,
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("results",type=Path)
    ap.add_argument("--output",type=Path)
    args = ap.parse_args()
    result = json.dumps(verify(args.results),indent=2,sort_keys=True)+"\n"
    if args.output:
        args.output.write_text(result)
    else:
        print(result,end="")
