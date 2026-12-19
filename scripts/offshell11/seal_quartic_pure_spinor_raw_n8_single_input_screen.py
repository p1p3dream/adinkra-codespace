#!/usr/bin/env python3
"""Exact necessary projective input screen for the exhibited eight-plus-two family."""
import hashlib
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
import json
from pathlib import Path

import sympy as sp

from build_quartic_pure_spinor_raw_n8_m3_gamma_rank import CONFIGS, EDGES
from probe_quartic_pure_spinor_raw_n8_joined_closure import (
    PRODUCTS, PRODUCTS_SHA, Panel, gram, m4, pc,
)

ROOT=Path(__file__).resolve().parents[2]
CLOSURE=ROOT/'docs/scalar-superfield-pure-spinor-raw-n8-m3-m4-closure-probes-20261201.json'
EXACT=(0,3,4)
OTHER=(1,2,5,6,7)

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def qr(x):
    return sp.Rational(x)

def row_data(m):
    return [[str(v) for v in row] for row in m.tolist()]

def singleton_zero_gate(product):
    # Weyl B at p=k equals -1/2 sum c_j r_j t_(15-j).
    # On the even active source the ordered radical crosses the odd t,
    # hence this evaluates as +1/2 c_j r_j wedge g_(15-j) on that source.
    panel=Panel()
    values=[defaultdict(F),defaultdict(F)]
    for j in range(16):
        for dst,octads in zip(values,panel.octads('128',(15-j,))):
            for word,v in m4.wedge({(j,):1},octads).items():
                dst[word]+=F((-1)**((j&5).bit_count()),2)*v
    a,b=(pc.clean(v) for v in values)
    assert len(a)==len(b)==57
    assert all(4*a.get(w,0)+13*b.get(w,0)==0 for w in a.keys()|b.keys())
    pivot=min(a)

    # Pin the isolated DD scalar graph factor to -2 B, not just an
    # abstract isotypic label. Here word () is the gamma-rank-zero form.
    tbl=gram.load_gamma()
    probe=gram.Probe((),(),tbl)
    lambda_D_checks=0
    for i in range(32):
        pure_label=gram.Probe(((i,1),),(),tbl)
        for j in range(32):
            value=dict(pure_label.form((0,1),(j,),0)).get((),0)
            assert value==-(i==j)
            lambda_D_checks+=1
    pair_checks=0
    for i,j in combinations(range(32),2):
        coeff=dict(probe.form((1,1),(i,j),0)).get((),0)
        b_coeff=F(-(-1)**((i&5).bit_count()),2) if i<16 and j==31-i else 0
        assert coeff==-2*b_coeff
        pair_checks+=1
    deleted=[]
    for index in (1,2):
        _,kind,ranks,legs,edge=product['independent_columns'][index]['graph']
        iso=[v for v in range(5) if ranks[v]==0 and v not in legs
             and CONFIGS[kind][0][v]==(1,1)
             and all(not n for (i,j),n in zip(EDGES,edge) if v in (i,j))]
        assert len(iso)==1
        deleted.append(dict(symbol=index+1,zero_based_deleted_vertex=iso[0]))
    return dict(dual_highest_mask=127,radical9_supports=[len(a),len(b)],
                nonzero_primitive_pair=[list(pivot),str(a[pivot]),str(b[pivot])],
                exact_B0_44=[(w,str(v)) for w,v in sorted(a.items())],
                exact_B0_84=[(w,str(v)) for w,v in sorted(b.items())],
                exact_4_to_13_combo_support=0,isolated_DD_pair_checks=pair_checks,
                isolated_DD_ratio_to_B=-2,isolated_lambda_D_checks=lambda_D_checks,
                operator_deletions=deleted)


def main():
    assert sha(PRODUCTS)==PRODUCTS_SHA
    p=json.loads(PRODUCTS.read_text())
    c=json.loads(CLOSURE.read_text())
    assert c['prior_receipt']==PRODUCTS_SHA
    tested=sp.Matrix([[qr(z) for z in q['corrected']] for q in c['probes']])
    assert tested.rank()==6
    exact_completions=[]
    for g in EXACT:
        graph=p['independent_columns'][g]['graph']
        _,kind,ranks,legs,edge=graph
        iso=[v for v in range(5) if ranks[v]==0 and v not in legs
             and CONFIGS[kind][0][v]==(0,1)
             and all(not n for (i,j),n in zip(EDGES,edge) if v in (i,j))]
        assert len(iso)==1
        # Source products of the operator completion from d of the
        # graph with this scalar lambda-D vertex deleted.
        y44=list(map(qr,p['actual_product_closure_rows'][g]['products']['44']['delta_m4']))
        y84=list(map(qr,p['actual_product_closure_rows'][g]['products']['84']['delta_m4']))
        assert y44[0]==y44[2]==y84[1]==0 and y44[1]==y84[2]
        assert tested[:,2*g:2*g+2]==sp.zeros(tested.rows,2)
        exact_completions.append(dict(symbol=g+1,zero_based_deleted_vertex=iso[0],
                                      m4_symbol_coefficients=[str(y84[0]),str(y44[1])]))
    def da(source,k,g):
        return qr(p['actual_product_closure_rows'][g]['products'][source]['delta_m4'][k])
    A=tested[:,[2*g for g in OTHER]]
    B=tested[:,[2*g+1 for g in OTHER]]
    C44=sp.Matrix([[da('44',k,g) for g in OTHER] for k in range(3)])
    C84=sp.Matrix([[da('84',k,g) for g in OTHER] for k in range(3)])
    # On b!=0 set b=1, a=t; force common m4 coefficients.
    t=sp.Symbol('t')
    T=t*C44+C84
    N=(t*A+B).col_join(T[1,:]-t*T[2,:])
    rr=len(c['probes'])
    ids=[(0,1,2,11,13),(1,2,11,13,rr)]
    minors=[sp.Poly(N[list(rows),:].det(),t).primitive()[1] for rows in ids]
    gcd=sp.gcd(*minors).clear_denoms()[1].primitive()[1]
    assert sp.expand(gcd.as_expr()-(13*t-4)**2)==0
    assert minors[1].eval(0)!=0 and N.subs(t,0).rank()==5
    # Infinity b=0 requires both W components c1,c3 to vanish; the
    # affine compatibility alone only catches one of them after homogenizing.
    infinity=A.col_join(C44[[0,2],:])
    piv=infinity.T.rref()[1]
    assert len(piv)==5
    inf_minor=infinity[list(piv),:].det()
    assert inf_minor!=0
    only=N.subs(t,sp.Rational(4,13))
    candidate=only.nullspace()
    assert candidate==[sp.eye(5)[:,0],sp.eye(5)[:,1]]
    completions=[]
    for x in candidate:
        W=(4*C44+13*C84)*x
        assert 13*W[1]==4*W[2]
        completions.append(dict(m3_nonexact_coefficients=[str(i) for i in x],
                                product_m4_coefficients=[str(i) for i in W],
                                shared_m4_symbol_coefficients=[str(W[0]/13),str(W[1]/4)]))
    assert [x['shared_m4_symbol_coefficients'] for x in completions]==[['-6144','256'],['0','-5120']]
    out=dict(schema='raw-n8-exhibited-family-necessary-single-input-screen-v1',
             product_sha256=PRODUCTS_SHA,closure_sha256=sha(CLOSURE),
             measured_closure_rows_exact_rank=6,conditional_upper_bound=10,
             exact_graph_completions=exact_completions,
             graph_indices_after_quotienting_proved_exact_directions=[i+1 for i in OTHER],
             affine_minors=[dict(rows=i,primitive_factorization=str(sp.factor(j.as_expr())))
                            for i,j in zip(ids,minors)],
             affine_minor_gcd=str(sp.factor(gcd.as_expr())),
             a_zero_augmented_rank=N.subs(t,0).rank(),
             b_zero_augmented_rank=5,b_zero_minor_rows=piv,b_zero_minor=str(inf_minor),
             only_ratio=[4,13],only_ratio_necessary_rank=only.rank(),
             candidate_completions=completions,
             exceptional_zero_gate=singleton_zero_gate(p),
             boundary='Exact single-input veto in the exhibited family at the null chart; the arbitrary linear span is not decided.')
    print(json.dumps(out,indent=2))

if __name__=='__main__':
    main()
