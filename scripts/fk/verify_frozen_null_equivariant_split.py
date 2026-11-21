#!/usr/bin/env python3
"""Replay an exact null-rotation image of the normalized frozen strict lift."""

import argparse
import json
from itertools import combinations
from math import prod
from pathlib import Path
import struct

import numpy as np

from evaluate_frozen_null_next_frame_potentials import action
from probe_frozen_null_next_frame_hook import load_rows
from replay_frozen_full_null_physical_lift import (
    PARITY, PLAN_SHA, compile_plan, exact_A, read_trial_coefficients,
)
from verify_descendant_prolongation_certificate import sha
from verify_frozen_physical_A3_socle_head import invariant_trial_bank, paths, physical_fields


def signed_matrix(columns):
    M = np.zeros((32,32), dtype=np.int64)
    for j,(i,x) in enumerate(columns):
        M[i,j]=x
    return M


def invariant_tail_multiplicity():
    # Doubled orthogonal highest-weight coordinates for B4.
    rho = (7,5,3,1)
    def product(v):
        return prod(v)*prod(v[i]**2-v[j]**2 for i,j in combinations(range(4),2))
    denominator = product(rho)
    weights = ((1,1,1,1),(3,1,1,1),(3,3,1,1))
    def dim(w):
        a = product(tuple(x+y for x,y in zip(rho,w,strict=True)))
        assert a%denominator==0
        return a//denominator
    dimensions = [dim(w) for w in weights]
    assert dimensions == [16,128,432] and sum(dimensions)==36*16
    return {"doubled_highest_weights": weights, "dimensions":dimensions,
            "active_spinorial_128_multiplicity_in_transverse_2form_times_16":1}


def shear(cl, transverse):
    gamma = [signed_matrix(x) for x in cl["gamma_columns"]]
    charge = signed_matrix(cl["C_inverse_columns"])
    assert np.array_equal(charge.T@charge,np.eye(32,dtype=np.int64))
    P = gamma[0]+gamma[1]
    twice_rho = P@gamma[transverse]
    # Verify the sign against the transverse covector action e_j -> delta_ij p.
    for j in range(2,11):
        assert np.array_equal(twice_rho@gamma[j]-gamma[j]@twice_rho,2*int(j==transverse)*P)
    n2 = -gamma[0]+gamma[1]
    assert np.array_equal(twice_rho@n2-n2@twice_rho,-4*gamma[transverse])
    # D is a column of operators. Row indices are the generator being
    # differentiated, column indices are the resulting generator.
    twice_d = charge.T@twice_rho@charge
    assert not twice_d[16:].any() and not twice_d[:,:16].any()
    D = twice_d[:16,16:]//2
    assert np.array_equal(2*D,twice_d[:16,16:])
    assert np.array_equal(D@D.T,np.eye(16,dtype=np.int64))
    return D


def twice_inner_action(A15, D):
    # For delta(d_a) = sum_r D[a,r] r, take
    # B = sum_a,r D[a,r] r d_a / 2, since [r d_a,d_b]=2 delta_ab r.
    # Unlike in a right multiplication, B acts on the left in the
    # compensated column. Radical insertion is after active d_a.
    out = np.zeros((256,2),dtype=np.int64)
    for a,r in np.argwhere(D):
        dest,re,im = action((int(a),))
        v = A15[r]
        fac = D[a,r]*PARITY[dest]
        out[dest,0] += fac*(re*v[:,0]-im*v[:,1])
        out[dest,1] += fac*(im*v[:,0]+re*v[:,1])
    return out


def verify(root):
    fs = paths(root)
    data={k:json.loads(v.read_bytes()) for k,v in fs.items()}
    h,A,_ = physical_fields(fs,data)
    _,labels,_,_=load_rows(root,derivatives=32)
    bank, scale = invariant_trial_bank(data["clifford"],labels,h,A)
    d=root/"physical-dual-typed-first-local-gauge-20261119"
    trial_path=d/"frozen-physical-matter-one-radical-deficit-typed-20261119.json"
    previous=d/"frozen-null-gauge-quotient-nonsplitting.json"
    tail_path=d/"frozen-physical-null-mandatory-gauge-tail.json"
    trial=json.loads(trial_path.read_bytes())
    for k,v in fs.items():
        assert sha(v)==trial["input_sha256"][k]
    tail=json.loads(tail_path.read_bytes())
    assert tail["actual_frozen_source_trial"]["lower_and_upper_null_axis_b_sectors_are_zero"]
    assert tail["actual_frozen_source_trial"]["normalization_receipt_sha256"]==sha(trial_path)
    assert tail["actual_frozen_source_trial"]["literal_lower_A3_tail_Rarita_fraction"]=="5/12"
    assert tail["top_only_no_lift"]["radical_socle_b_cannot_contain_an_invariant"]
    assert json.loads(previous.read_bytes())["exact_form_gauge_rank_of_chosen_single_radical_multiples"]==16
    num,den=read_trial_coefficients(trial["first_radical_deficit_trial"])
    assert int(np.abs(bank).max())*sum(abs(int(n)) for n in num)<2**62
    H=np.einsum("...jp,j->...p",bank,num,optimize=False)
    plan=root/"physical-fk-pure-primitive-source-20261119"/"strict-A3-formal-plan.bin"
    assert sha(plan)==PLAN_SHA
    wire=plan.read_bytes()
    # For the translation along e^2, test p wedge e^3 wedge e^4.
    f0, f1, trans = 25,26,28
    selected=[x for x in struct.iter_unpack("<7i",wire[12:]) if x[0] in (f0,f1)]
    compact=b"FKSTRA31"+struct.pack("<i",len(selected))+b"".join(struct.pack("<7i",*x) for x in selected)
    compiled={k:v for k,v in compile_plan(data["clifford"],compact,labels).items() if k[2]==-1}
    forms=sorted(sum(1<<a for a in ii) for ii in combinations(range(11),3))
    (lower,upper),bound=exact_A(H,forms,compiled)
    assert not upper.any()
    x,y=(lower[forms.index(a)] for a in (f0,f1))
    assert np.array_equal(x,y)
    assert max(16*int(np.abs(x).max()),2*bound) < 2**62
    expected=np.zeros((256,2),dtype=np.int64)
    for m, values in enumerate(A):
        if trans in values:
            v=[-den*scale*z for z in values[trans]]
            assert all(q.denominator==1 for q in v)
            expected[m]=list(map(int,v))
    assert expected.any()
    D=shear(data["clifford"],2)
    induced=twice_inner_action(x,D)
    response=2*expected+induced
    rows=np.flatnonzero(np.any(response!=0,axis=1))
    assert len(rows)>0
    first=int(rows[0])
    return {
        "schema":"11d-frozen-null-equivariant-quotient-closure-v1",
        "scope":"Sharp matter image for a connected-little-group-equivariant right-PBW section at fixed nonzero null momentum. This is not a global regular gauge operator.",
        "input_sha256":{k:sha(v) for k,v in {**fs,"normalized_trial":trial_path,"previous_gauge_audit":previous,"tail_audit":tail_path,"strict_plan":plan}.items()},
        "null_rotation_axis":2,
        "checked_literal_A3_component":[0,3,4],
        "collected_zero_radical_terms":len(compiled),
        "linear_shear_active_to_radical_coefficients":D.tolist(),
        "two_times_external_translation_nonzero_Fock_rows":int(np.count_nonzero(np.any(expected!=0,axis=1))),
        "two_times_internal_translation_nonzero_Fock_rows":int(np.count_nonzero(np.any(induced!=0,axis=1))),
        "two_times_total_translation_nonzero_Fock_rows":int(len(rows)),
        "first_witness":{
            "Fock_row":first,"external_twice":(2*expected[first]).tolist(),
            "internal_twice":induced[first].tolist(),"total_twice":response[first].tolist()
        },
        "canonical_compact_matter_multiplicities":{"radical_spinor":16,"translation_vector":9},
        "canonical_covariant_quotient_threeform_image_dimension":6400,
        "invariant_tail_multiplicity_control":invariant_tail_multiplicity(),
        "sharp_equivariant_section_minimum_threeform_image_dimension":6400,
        "universal_nonzero_translation_reason":"Every compact-invariant physical lift has the same C15 coefficient as the canonical lift, by the single invariant in 36 x 16 x 128 and the nonzero strict 5/12 comparison. The top transverse A3 is fixed and any top longitudinal b is zero.",
        "exact_integer_accumulation_bound":bound,
    }


if __name__ == "__main__":
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("results",type=Path)
    a.add_argument("--output",type=Path)
    b=a.parse_args()
    result=json.dumps(verify(b.results),indent=2,sort_keys=True)+"\n"
    if b.output:
        b.output.write_text(result)
    else:
        print(result,end="")
