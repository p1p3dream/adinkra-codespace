#!/usr/bin/env python3
"""Parity/center directional obstruction and thick-support compact checks."""
from argparse import ArgumentParser
import json
from pathlib import Path

import numpy as np
from sympy import I, Matrix, Poly, QQ, Symbol, expand, simplify
from sympy.matrices.normalforms import smith_normal_form

from seal_component_euler_action_signature import D, S, sha


def active_orientation(root, flat):
    meta=json.loads((root/"docs/11d-offshell-work/P00/legacy-layouts.json").read_bytes())
    gamma=root/meta["formats"]["H1760MJ1"]["path"]
    assert sha(gamma)==flat["opposite_null_literal_controls"]["source_gamma_sha256"]
    v=np.frombuffer(gamma.read_bytes(),dtype="i1",offset=8+2*1024*8,count=(D+1)*S*S)
    v=v.reshape(D+1,S,S).astype(np.int64)
    G=v[0]@v[1]
    h=v[-1]@(v[0]+v[1])
    k=np.diag(h)
    a=np.where(k!=0)[0]
    n=np.where(k==0)[0]
    assert np.array_equal(h,np.diag(k)) and list(k[a])==[2]*16
    assert len(a)==len(n)==16
    expect=np.zeros(S,dtype=np.int64)
    expect[a]=-1
    expect[n]=1
    assert np.array_equal(G,np.diag(expect))
    # The formal odd dual is -Q^T P. Moving P and reversing the active
    # word produce the two signs below; both are + for 16 generators.
    n_act=len(a)
    moving=(-1)**(n_act+n_act*(n_act-1)//2)
    reversal=(-1)**(n_act*(n_act-1)//2)
    assert moving*reversal==1 and (-I)**n_act==1
    return {"active_labels":len(a),"radical_labels":len(n),
            "continued_boost_scalar_on_active":"-i","continued_boost_scalar_on_radical":"+i",
            "active_volume_transport_sign":1,"active_volume_formal_dual_transpose_sign":1}


def thick_control():
    t=Symbol("t")
    b=1+t*t
    A=Matrix.diag(b**2,b**3)
    augmented=A.row_join(Matrix((1,b)))

    def length(M):
        Z=smith_normal_form(M,domain=QQ.poly_ring(t))
        return sum(Poly(Z[i,i],t).degree() for i in range(min(Z.shape)) if Z[i,i])

    full=length(A)
    coker=length(augmented)
    assert (full,coker,full-coker)==(10,6,4)
    assert length(A.T)==full and length(augmented.T)==coker
    return {"quadric_polynomial":str(b),"two_thick_orders":[2,3],
            "length_before_on_line":full,"image_length_of_one_section":full-coker,
            "length_after_on_line":coker,"generic_multiplicity_pair":[5,2]}


def seal(root,flat,harmonic,one_sided,replacement):
    f,h,w,g=(json.loads(p.read_bytes()) for p in (flat,harmonic,one_sided,replacement))
    assert f["reduced_physical_active_simple_count_must_be_even"]
    assert w["directional_quadric_generic_rank_plus_minus"]==[1,0]
    assert g["replacement_parity_and_center_relative_to_physical_label"]==[-1,-1]
    return {
        "schema":"11d-flat-directional-four-grade-even-wave-kernel-v1",
        "source_sha256":{k:sha(p) for k,p in (("old_flat_gate",flat),("unequal_harmonic_gate",harmonic),
                        ("one_sided_wave",one_sided),("graded_replacement",replacement))},
        "literal_active_volume_orientation":active_orientation(root,f),
        "directional_quadric_multiplicity_cycle_intersection_quantum":2,
        "transported_radical_trivial_physical_count_even_in_each_reduced_parity_and_center_label":True,
        "paired_directional_label_rule":{"free":"same label, opposite degree","torsion":"flip parity and center"},
        "thick_directional_cohomology_and_section_smith_control":thick_control(),
        "scope":"coherent directional cohomology supported on a single irreducible quadric, with transported graded field and physical kernels; finite polynomial strict flat Lorentz quotient is a special case. No smooth-frame, torsion, or radical-nontrivial kernel claim."
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for field in ("root","flat","harmonic","one_sided","replacement","output"):
        p.add_argument(field,type=Path)
    a=p.parse_args()
    z=seal(a.root,a.flat,a.harmonic,a.one_sided,a.replacement)
    with a.output.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
