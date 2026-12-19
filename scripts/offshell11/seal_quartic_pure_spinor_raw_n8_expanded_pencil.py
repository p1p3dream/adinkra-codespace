#!/usr/bin/env python3
"""Exact necessary common-input strata after appending all three m=3 projections."""
from functools import reduce
from math import gcd, lcm
from pathlib import Path
import json
import hashlib

import sympy as S

from build_quartic_pure_spinor_raw_n8_m3_gamma_rank import CONFIGS, EDGES

ROOT=Path(__file__).resolve().parents[2]
P='scalar-superfield-pure-spinor-raw-n8-'
D=ROOT/'docs'


def read(s):
    p=D/(P+s+'-20261201.json')
    return json.loads(p.read_text()),hashlib.sha256(p.read_bytes()).hexdigest()


def strings(v):
    return [str(x) for x in v]


def modular_nullspace(A,f,t):
    rows=[[S.Poly(q,t,domain=S.QQ).rem(f) for q in row] for row in A.tolist()]
    lead=0;n=A.cols;piv=[]
    for j in range(n):
        k=next((k for k in range(lead,len(rows)) if rows[k][j]),None)
        if k is None:continue
        rows[lead],rows[k]=rows[k],rows[lead]
        u=rows[lead][j].invert(f)
        rows[lead]=[(x*u).rem(f) for x in rows[lead]]
        for k in range(len(rows)):
            if k==lead or not rows[k][j]:continue
            z=rows[k][j]
            rows[k]=[(a-z*b).rem(f) for a,b in zip(rows[k],rows[lead])]
        piv.append(j);lead+=1
    lo=[]
    for j in range(n):
        if j in piv:continue
        v=[S.Integer(0)]*n;v[j]=S.Integer(1)
        for k,i in enumerate(piv):v[i]=-rows[k][j].as_expr()
        assert all(S.Poly(u,t,domain=S.QQ).rem(f)==0 for u in A*S.Matrix(v))
        lo.append(strings(v))
    return len(piv),lo


def main():
    prod,p=read('m3-gamma-products')
    joined,j=read('m3-m4-closure-probes')
    extra,e=read('m3-projected-products')
    assert joined['prior_receipt']==p and extra['closure_sha256']==j
    rr=S.Matrix([list(map(S.Rational,u['corrected']+v['corrected']))
                 for u,v in zip(joined['probes'],extra['closure_rows'],strict=True)])
    rows=list(rr.T.rref()[1])
    assert len(rows)==6
    ex=(0,3,4)
    assert all(rr[:,2*i:2*i+2]==S.zeros(rr.rows,2) for i in ex)
    ix=[0+i for i in range(11) if i not in ex]
    delta=[g['products'][s]['delta_m4'] for g in prod['actual_product_closure_rows'] for s in ('44','84')]+extra['delta_m4']
    DD=list(map(lambda r:list(map(S.Rational,r)),delta))
    A=rr[rows,[2*i for i in ix]]
    B=rr[rows,[2*i+1 for i in ix]]
    C44=S.Matrix([[DD[2*i][k] for i in ix] for k in range(3)])
    C84=S.Matrix([[DD[2*i+1][k] for i in ix] for k in range(3)])
    t=S.Symbol('t')
    T=t*C44+C84
    N=(t*A+B).col_join(T[1,:]-t*T[2,:])
    minors=[]
    for j0 in range(8):
        M=N[:,[i for i in range(8) if i!=j0]]
        # Six rows linear, last row quadratic: degree at most eight.
        samples=[(v,M.subs(t,v).det()) for v in range(9)]
        q=S.Poly(S.interpolate(samples,t),t,domain=S.QQ)
        assert q.eval(9)==M.subs(t,9).det()
        minors.append(q)
    G=reduce(S.gcd,minors)
    primitive=G.clear_denoms()[1].primitive()[1]
    fact=S.factor_list(primitive)
    ker=[(-1)**i*q.exquo(G) for i,q in enumerate(minors)]
    assert all(q.degree()<=0 for q in ker)
    q0=[q.nth(0) for q in ker]
    mult=lcm(*(x.q for x in q0))
    kv=[int(x*mult) for x in q0];div=gcd(*kv)
    kv=[x//div for x in kv]
    if next(x for x in kv if x)<0:kv=[-x for x in kv]
    assert kv==[1680,51,0,0,0,676,1260,0]
    kval=S.Matrix(kv)
    assert all(S.expand(x)==0 for x in N*kval)
    C=T*kval
    assert all(S.expand(x-y)==0 for x,y in zip(C,(-10321920*(13*t-3),-107520*t,-107520)))
    strata=[]
    for f,k in fact[1]:
        rank,space=modular_nullspace(N,f.monic(),t)
        strata.append(dict(factor=str(f.as_expr()),power=k,rank=rank,necessary_kernel=space))
    inf=A.col_join(C44[[0,2],:])
    infrows=list(inf.T.rref()[1]);assert len(infrows)==8
    a0=B.col_join(C84[1,:])
    at4=N.subs(t,S.Rational(4,13))
    z=at4.nullspace()
    assert z==[S.eye(8)[:,i] for i in (0,1,5,6)]
    zz=[]
    for v in z:
        u=(4*C44+13*C84)*v
        assert 13*u[1]==4*u[2]
        zz.append(dict(symbol=ix[next(i for i,x in enumerate(v) if x)]+1,
                       m4=[str(u[0]/13),str(u[1]/4)]))
    bzero,hzero=read('single-input-screen')
    g0=bzero['exceptional_zero_gate']
    assert g0['exact_4_to_13_combo_support']==0 and g0['isolated_DD_ratio_to_B']==-2
    # The two new directions at 4:13 are exterior eigenprojections of X1.
    # B is invariant, so the exterior Casimir projector moves through wedge B.
    comp,_=read('m3-complement')
    assert all(w['original_graph']==1 for w in comp['added_projector_symbols'][:2])
    iso=[]
    for k in (0,1,2):
        _,kind,ranks,legs,edge=prod['independent_columns'][k]['graph']
        verts=[i for i in range(5) if ranks[i]==0 and i not in legs
               and CONFIGS[kind][0][i]==(1,1)
               and all(not n for (a,b),n in zip(EDGES,edge) if i in (a,b))]
        assert len(verts)==1
        iso.append(verts[0])
    quartic=next(f for f,_ in fact[1] if f.degree()==4)
    assert quartic.is_irreducible and quartic.count_roots(-S.oo,S.oo)==2
    assert extra['generic_nonzero_output']['coordinates']=='-46448640'
    print(json.dumps(dict(schema='raw-n8-expanded-11-plus-2-necessary-pencil-v1',
                          projected_products_sha256=e,original_products_sha256=p,closure_probe_sha256=j,
                          sampled_rows_rank=6,independent_row_indices=rows,
                          retained_m3_indices=[i+1 for i in ix],
                          maximal_minors_factored=[str(S.factor(c.as_expr())) for c in minors],
                          maximal_minor_primitive_gcd=str(S.factor(primitive.as_expr())),
                          finite_exceptional_strata=strata,
                          a_zero_rank=a0.rank(),b_zero_rank=inf.rank(),
                          infinity_minor_rows=infrows,infinity_minor=str(inf[infrows,:].det()),
                          generic_rank=7,generic_kernel=kv,
                          generic_completion=strings(map(S.factor,C)),
                          at_4_to_13_zero_outputs=zz,
                          exceptional_B_factor_certificate=dict(prior_seed_sha256=hzero,
                                                                scalar_DD_vertices_in_X1_X2_X3=iso,
                                                                unprojected_B_factor=[2,3],
                                                                projected_B_factor=[9,10]),
                          quartic_real_roots=2,
                          generic_nonzero_field_at_1_to_1=extra['generic_nonzero_output'],
                          scope='Necessary affine/endpoints for sampled closure; the 4:13 stratum is exactly zero modulo old proved exacts. Other survivors have no full closure or physical verdict.'),
                     indent=2))

if __name__=='__main__':
    main()
