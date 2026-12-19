#!/usr/bin/env python3
"""Bind the finite normal-order bound for the strict matter curvature map."""

import argparse
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from verify_descendant_prolongation_certificate import sha
from verify_frozen_null_equivariant_split import signed_matrix
from verify_frozen_null_global_lift_bound import check_clifford_chart


def verify(root):
    base=root/"physical-dual-typed-first-local-gauge-20261119"
    cl=root/"physical-fk-pure-primitive-source-20261119"/"null-clifford-section-complete-fixture.json"
    gram=base/"frozen-flat-A3-timelike-gram.json"
    null=base/"frozen-flat-A3-null-complete-kernel.json"
    split=base/"frozen-null-equivariant-split.json"
    g=json.loads(gram.read_bytes())
    assert g["kernel_on_timelike_fibre"]==0
    assert g["gram_positive_lower_bound"]==32
    assert g["projection_columns_T2_e0_wedge"]==1440
    assert json.loads(split.read_bytes())["sharp_equivariant_section_minimum_threeform_image_dimension"]==6400
    raw=json.loads(cl.read_bytes())
    gamma=[signed_matrix(x) for x in raw["gamma_columns"]]
    P,N2=gamma[0]+gamma[1],-gamma[0]+gamma[1]
    plus,minus=P@N2,N2@P
    assert np.array_equal(plus@P,P@minus)
    assert np.array_equal(minus@N2,N2@plus)
    assert np.array_equal(plus@P,4*P) and np.array_equal(minus@N2,4*N2)
    assert int(np.trace(plus))==int(np.trace(minus))==64

    # p=t b(t^-1) p_ref, t=tau^2, q=tau^4. Boost weights
    # of the vector are -2,0,+2 in tau. The Clifford-algebra
    # dilation from old to new divides each spin generator by tau.
    v=(-2,*([0]*9),2)
    spin=(-1,1)
    weighted_spin=tuple(s-1 for s in spin)
    assert weighted_spin==(-2,0)
    exponents=[(-2*min(k,16),-2*max(k-16,0)) for k in range(33)]
    assert min(a for a,b in exponents)==-32
    assert all(b<=0 for a,b in exponents)
    wp={k:min(sum(s) for s in combinations(v,k)) for k in (2,3,4)}
    inv={k:-max(sum(s) for s in combinations(v,k)) for k in (2,3,4)}
    assert set(wp.values())==set(inv.values())=={-2}
    source_pole=32-wp[3]
    # No inverse-PBW pole, since all the forward PBW exponents are
    # nonpositive. Explicit p/D scaling has weights tau^2 and tau^3.
    output_inv_and_rescaling={
        "fourform":-inv[4]+2,
        "rarita_curl":-inv[2]+1+3,
    }
    worst=source_pole+max(output_inv_and_rescaling.values())
    assert source_pole==34 and worst==40
    deck_order=4
    q_bound=worst//deck_order
    assert q_bound==10
    return {
        "schema":"11d-strict-matter-normal-thickening-bound-v1",
        "scope":"Strict three-form-to-(four-form, derived Rarita curl) symbol on smooth nonzero-momentum charts. Not a bound for the source presentation or data at the vertex.",
        "input_sha256":{str(p.relative_to(root)):sha(p) for p in (cl,gram,null,split)},
        "reference_chart_controls":check_clifford_chart(raw),
        "normal_parameter":"q=p^2=tau^4",
        "source_clifford_forward_exponent_interval_by_exterior_degree_in_tau":exponents,
        "fourform_and_rarita_output_inverse_with_dilation_pole_in_tau":output_inv_and_rescaling,
        "source_threeform_transport_pole_in_tau":source_pole,
        "left_inverse_pole_at_most_in_tau":worst,
        "left_inverse_pole_at_most_in_q_after_deck_averaging":q_bound,
        "curvature_flat_matter_potential_restriction_zero_from_thickening_order":q_bound+1,
        "sharp_elementary_divisor_exponents_not_calculated":True,
    }


if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("results",type=Path)
    a.add_argument("--output",type=Path)
    b=a.parse_args()
    result=json.dumps(verify(b.results),indent=2,sort_keys=True)+"\n"
    if b.output:
        b.output.write_text(result)
    else:
        print(result,end="")
