#!/usr/bin/env python3
"""Emit and check the constrained and free curvature-invisible gauge repairs."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from math import comb
from pathlib import Path

from seal_corrected_line_nonuniform_origin_survivor import ell
from solve_descendant_prolongations import echelon


N=11
SPIN=32


def add(out,key,c):
    z=out.get(key,0)+c
    if z:
        out[key]=z
    elif key in out:
        del out[key]


def ident(n):
    return [{(j,()):1} for j in range(n)]


def compose(a,b):
    out=[]
    for col in b:
        y={}
        for (j,p),c in col.items():
            for (k,q),d in a[j].items():
                add(y,(k,tuple(sorted((*p,*q)))),c*d)
        out.append(y)
    return out


def form(dim):
    src=list(combinations(range(N),dim))
    target={z:j for j,z in enumerate(combinations(range(N),dim+1))}
    return [{(target[tuple(sorted((a,*I)))],(a,)):(-1)**sum(i<a for i in I)
             for a in range(N) if a not in I} for I in src]


def shift(cols,delta,coef=1):
    return [{(r+delta,p):coef*c for (r,p),c in x.items()} for x in cols]


def encode(cols):
    return [[[r,list(m),v] for (r,m),v in sorted(col.items())] for col in cols]


def decode_form(cols,form_degree):
    shape={t:i for i,t in enumerate(combinations(range(N),form_degree))}
    return [{(shape[tuple(t)],tuple(m)):c for t,m,c in col} for col in cols]


def sha(x):
    return sha256(x.read_bytes()).hexdigest()


def zero(out):
    return all(not col for col in out)


def cubic_jet(origin):
    raw=json.loads(origin.read_text())
    assert raw['base']['hilbert_function']==[1,11,11,1]
    hd=raw['base']['hilbert_function']
    rk={}
    for k in range(3):
        cols=[]
        for a in range(N):
            for F in combinations(range(N),k):
                col={}
                for b in range(N):
                    if b in F:
                        continue
                    G=tuple(sorted((b,*F)))
                    c=(-1)**sum(j<b for j in F)
                    for u in range(N):
                        add(col,(u,G),Q(c*ell(tuple(sorted((u,a,b))))))
                cols.append(col)
        rk[k]=[comb(N,k),len(echelon(cols)),comb(N,k+1),0]
    assert [rk[k][1] for k in range(3)]==[11,110,495]

    def h_at(k):
        prior=([0]+rk[k-1]) if k else [0]*5
        return [hd[d]*comb(N,k)-rk[k][d]-prior[d] for d in range(4)]
    e_f=[hd[d]*55-([0]+rk[1])[d] for d in range(4)]
    e_s=[SPIN*d for d in hd]
    i_f=rk[2]
    i_s=[32,352,352,0]
    nonlift=[sum(a)-sum(b) for a,b in ((e_f,i_f),(e_s,i_s))]
    assert tuple(nonlift)==(429,32) and h_at(2)==[0,99,330,0]
    assert h_at(1)==[0,10,55,0] and h_at(0)==[0,0,0,1]
    return dict(input_sha256=sha(origin),rank_exterior_gauge_by_form_degree_and_parameter_momentum_degree=rk,
        constrained_form_image_module_dimensions_by_parameter_degree=e_f,
        constrained_spinor_image_module_dimensions_by_parameter_degree=e_s,
        conventional_form_gauge_image_dimensions_by_parameter_degree=i_f,
        conventional_spinor_gauge_image_dimensions_by_parameter_degree=i_s,
        constrained_added_module_dimension_per_PBW_basis=sum(e_f)+sum(e_s),
        actual_ordinary_matter_target_gauge_image_dimension_per_PBW_basis=sum(i_f)+sum(i_s),
        constrained_readout_kernel_form_spinor_dimensions=nonlift,
        literal_form_tower_homology_after_T_at_scalar_lambda_and_B=[h_at(k) for k in range(3)],
        free_87_source_parameter_tower_remains_split_exact=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('results',type=Path)
    a=p.parse_args()
    out=a.results/'physical-dual-typed-first-local-gauge-20261119'
    minp=out/'frozen-gauge-tower-minimum-operator.json'
    missing=out/'frozen-strict-missing-gauge-module.json'
    target=json.loads(minp.read_text())
    betti=json.loads(missing.read_text())['minimal_Betti_by_homological_degree']
    assert [x['free_rank'] for x in betti]==[87,11,1]

    e0,e1,e2,e3=(form(i) for i in range(4))
    assert e0==decode_form(target['d3_to_lambda'],1)
    assert e1==decode_form(target['d2_to_B'],2)
    assert e2==decode_form(target['K_B_to_added_even_threeform'],3)
    assert [len(x) for x in (e0,e1,e2,e3)]==[1,11,55,165]
    assert zero(compose(e1,e0)) and zero(compose(e2,e1)) and zero(compose(e3,e2))
    sv=[{(i*SPIN+s,(i,)):1 for i in range(N)} for s in range(SPIN)]
    assert sv==[{(v*SPIN+s,tuple(m)):c for (v,s),m,c in col} for col in target['psi_on_odd_spinor']]
    ps=[{(r*SPIN+s,p):c for (r,p),c in col.items()} for col in e1 for s in range(SPIN)]
    assert zero(compose(ps,sv))

    # Literal target matter gauges and curvature maps, independent of the old frame.
    ordinary_K=e2+shift(sv,165)
    ordinary_curl=e3+shift(ps,330)
    assert len(ordinary_K)==87 and len(ordinary_curl)==517
    assert sum(map(len,ordinary_K))==847
    assert zero(compose(ordinary_curl,ordinary_K))

    # The free added fields have the same readout as ordinary gauge parameters.
    # Source parameters are ordered (B, epsilon, nu). Relations are (lambda, t).
    K0=ident(87)+shift(e1,0,-1)
    d1=[x|{(87+j,()):1} for j,x in enumerate(e1)]+shift(e0,87,-1)
    d2=[e0[0]|{(11,()):1}]
    P0=ident(87)+[{} for _ in range(11)]
    P1=ident(11)+[{}]
    P2=ident(1)
    d1target=e1
    assert zero(compose(K0,d1)) and zero(compose(d1,d2))
    assert compose(ordinary_K,K0)==compose(ordinary_K,P0)
    assert compose(P0,d1)==compose(d1target,P1)
    assert compose(P1,d2)==compose(e0,P2)
    assert zero(compose(ordinary_curl,compose(ordinary_K,K0)))

    U0=ident(87)+[x|{(87+j,()):1} for j,x in enumerate(shift(e1,0,-1))]
    I0=ident(87)+[x|{(87+j,()):1} for j,x in enumerate(e1)]
    U1=ident(11)+[shift(e0,0,-1)[0]|{(11,()):1}]
    I1=ident(11)+[e0[0]|{(11,()):1}]
    assert compose(U0,I0)==compose(I0,U0)==ident(98)
    assert compose(U1,I1)==compose(I1,U1)==ident(12)
    assert compose(K0,I0)==P0
    assert compose(U0,compose(d1,I1))==shift(ident(11),87)+[{}]
    assert compose(U1,d2)==[{(11,()):1}]
    minimum_parameters=[87+betti[1]['free_rank'],betti[1]['free_rank']+betti[2]['free_rank'],betti[2]['free_rank']]
    assert minimum_parameters==list(map(len,(K0,d1,d2)))==[98,12,1]

    data=dict(schema='11d-frozen-strict-pure-gauge-repairs-v1',
        input_sha256={'ordinary_target_literal_axes':sha(minp),'missing_polynomial_module':sha(missing)},
        column_entry_layout=['zero_based_output_slot','sorted_momentum_monomial','integer_coefficient'],
        common={'old_frame_and_scale_and_vector_K_unchanged':True,
            'new_curvature_columns_identically_zero':True,'ordinary_matter_target_readout':encode(ordinary_K),
            'target_form_reducibility_d1':encode(e1),'target_form_reducibility_d2':encode(e0),
            'new_ordinary_target_gauge_terms':847,'old_defect_descendant_not_repaired':True},
        constrained={'added_module':'image of ordinary_matter_target_readout, as a regular PBW module',
            'generic_component_rank':77,'minimal_syzygy_ranks':[87,11,1],
            'literal_parameter_order':['B (55)','epsilon (32)'],
            'K_matter_to_added_module':'quotient of the 87 parameters by d1',
            'intrinsic_linear_constraints':['p wedge C_3 = 0','p wedge chi_(1,spinor) = 0'],
            'tower_preserved_over_polynomial_ring_and_exact_null_quadric':True,
            'nonflat_base_change_note':'Tensor the image module or its presentation; do not redeclare it as the whole specialized kernel.'},
        free={'added_free_fields':87,'new_field_order':['B-like field (55)','spinor field (32)'],
            'K_matter_source_parameters':['B (55)','epsilon (32)','nu (11)'],
            'minimal_parameter_ranks_given_degreewise_surjective_projection_and_separate_old_vector_block':minimum_parameters,
            'K_matter':encode(K0),'source_d1':encode(d1),'source_d2':encode(d2),
            'projection_to_target_at_parameter_levels':[encode(P0),encode(P1),encode(P2)],
            'source_parameter_triangular_changes':[encode(U0),encode(U1)],
            'inverses_of_parameter_triangular_changes':[encode(I0),encode(I1)],
            'pure_added_complex_splits_into_identity_pairs':True},
        nonuniform_origin_specialization=cubic_jet(a.results/'physical-fk-corrected-line-nonuniform-origin-survivor-20261119'/'sealed.json'),
        scope='Two least curvature-invisible ordinary gauge comparisons relative to the frozen strict extraction. Constrained uses the literal source tower; free changes the source tower. Neither produces new physical curvature or a positive frozen off-shell F.')
    print(json.dumps(data,indent=2,sort_keys=True))


if __name__=='__main__':
    main()
