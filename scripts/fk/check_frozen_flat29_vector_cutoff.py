#!/usr/bin/env python3
"""Certify the lower Clifford symbol of the ordinary PBW29 vector gauge."""

import argparse
from collections import Counter
from fractions import Fraction
from math import comb
from pathlib import Path

import numpy as np

from count_frozen_Maxwell_top_packet import SPIN,VECTOR,ZERO,plus,tensor
from count_frozen_physical_anchor_packets import donor
from run_frozen_flat_top_leading import load,put,sh


def cols_exact(a):
    w=[list(map(Fraction,map(int,r))) for r in a]
    piv=[]
    for c in range(a.shape[1]):
        i=len(piv)
        k=next((j for j in range(i,len(w)) if w[j][c]),None)
        if k is None:continue
        w[i],w[k]=w[k],w[i]
        d=w[i][c]
        w[i]=[x/d for x in w[i]]
        for j in range(i+1,len(w)):
            q=w[j][c]
            if q:w[j]=[x-q*y for x,y in zip(w[j],w[i],strict=True)]
        piv.append(c)
    return piv


def mod_minor(a,p):
    x=a.copy()%p
    ii=np.arange(len(x))
    sw=0;det=1;r=0
    for j in range(x.shape[1]):
        k=np.flatnonzero(x[r:,j])
        if not len(k):continue
        k=r+int(k[0])
        if k!=r:
            x[[k,r]]=x[[r,k]]
            ii[[k,r]]=ii[[r,k]]
            sw^=1
        y=int(x[r,j]);det=(det*y)%p
        z=(x[r+1:,j]*pow(y,-1,p))%p
        x[r+1:,j:]=(x[r+1:,j:]-z[:,None]*x[r,j:])%p
        r+=1
    assert r==x.shape[1]
    return ii[:r].tolist(),det*((-1)**sw)%p


def exterior_characters(weights,maximum):
    out=[Counter() for _ in range(maximum+1)]
    out[0][ZERO]=1
    for i,w in enumerate(weights,1):
        for j in range(min(i,maximum),0,-1):
            for x,m in out[j-1].items():
                out[j][plus(x,w)]+=m
    assert all(sum(v.values())==comb(len(weights),j) for j,v in enumerate(out))
    return out


def check_radical_tail(fixture,stage,highest,pbw_degree):
    from classify_frozen_flat30_quadratic import old_order
    from evaluate_frozen_Maxwell_recoupled_metric import ANCHOR
    from stage_frozen_Maxwell_top_intertwiners import action_basis,gamma_matrices

    c=load(fixture)
    W,T,_,_,S,V,_=action_basis(c)
    Z=np.load(stage)
    assert np.array_equal(S,Z['S'][...,0]+1j*Z['S'][...,1])
    assert np.array_equal(ANCHOR,Z['p'][...,0]+1j*Z['p'][...,1])
    C=np.zeros((32,32),dtype=np.int64)
    for j,(i,e) in enumerate(c['C_inverse_columns']):C[i,j]=-e
    G=gamma_matrices(c)
    B=(1j*S.T@C@(G[7]+1j*G[8])@S)/2
    assert np.array_equal(B,Z['B'][...,0]+1j*Z['B'][...,1])
    assert np.array_equal(B,B.T)
    active=np.any(B!=0,axis=0)
    assert int(active.sum())==16 and cols_exact(np.asarray(B.imag,dtype=np.int64))==np.flatnonzero(active).tolist()
    assert not B.real.any()
    assert {W[i][3] for i in np.flatnonzero(active)}=={1}
    assert {W[i][3] for i in np.flatnonzero(~active)}=={-1}
    div=ANCHOR@V
    assert np.flatnonzero(div).tolist()==[7] and T[7]==(0,0,0,2,0)
    radical=exterior_characters([W[i] for i in np.flatnonzero(~active)],16)
    records=[]
    h=old_order(highest)
    for d in range((pbw_degree-15)//2,pbw_degree//2+1):
        r=pbw_degree-2*d
        base=list(h);base[3]-=2*d
        widths=[radical[r][tuple(x-y for x,y in zip(base,v,strict=True))] for v in T]
        nonlongitudinal=sum(n for n,u in zip(widths,div,strict=True) if not u)
        assert nonlongitudinal==0
        records.append(dict(momentum_degree=d,exterior_degree=r,cyclic_anchor_weight=base,
            active_contraction_zero_cells=sum(widths),simultaneously_zero_scale_cells=nonlongitudinal))
    return dict(cartesian_to_weight_stage_sha256=sh(stage),radical_boost=-1,
        vector_slot_removed_by_divergence=7,top_parameter_tail_tests=records)


def run(fixture,gauge,report,stage=None,pbw_degree=29):
    d=load(fixture);w=load(gauge)
    assert w['all_11_vector_parameters_exact_A3_zero']
    assert w['metric_equals_literal_gradient_PBW_entries']==121
    v=d['reference_momentum']; assert v==[1,1,*([0]*9)]
    B=np.array(d['D_bracket_imaginary_coefficients'],dtype=np.int64)
    assert B.shape==(32,32) and np.array_equal(B,B.T)
    columns=cols_exact(B)
    assert len(columns)==16
    act=B[:,columns]
    eta=[-1,*([1]*10)]
    gam=np.zeros((11,32,32),dtype=np.int64)
    for a,g in enumerate(d['gamma_columns']):
        for s,(t,z) in enumerate(g):gam[a,t,s]=z
    I=np.eye(32,dtype=np.int64)
    for a in range(11):
        for b in range(11):
            assert np.array_equal(gam[a]@gam[b]+gam[b]@gam[a],2*eta[a]*int(a==b)*I)
    # src/physical_fk_trace_compensated_full_source.rs::Input::xi_scaled:
    # raw dual H_v[s] takes coefficient (Gamma_b Gamma_v)[d,s] at D_d,
    # with vector-index sign eta[b]. This is a nonzero scale of Pi.
    Pi=np.block([[11*I*int(b==v)-eta[b]*(gam[b]@gam[v]).T
                  for b in range(11)] for v in range(11)])
    assert np.array_equal(Pi@Pi,11*Pi)
    A=Pi@np.kron(np.eye(11,dtype=np.int64),act)
    assert A.shape==(352,176)
    rows,det=mod_minor(A,257)
    assert det
    assert pbw_degree in (28,29)
    wt=(5,5,5,1,1) if pbw_degree==29 else (6,6,6,0,0)
    chars=exterior_characters(SPIN,16)
    stop=pbw_degree//2+1 if stage is not None else (pbw_degree-15)//2
    levels=tuple(min(pbw_degree-2*k,32-pbw_degree+2*k) for k in range(stop))
    for v in chars:
        assert all(n==v[tuple(-z for z in w)] for w,n in v.items())
    m=[donor(tensor(chars[r],Counter(VECTOR)),k).get(wt,0) for k,r in enumerate(levels)]
    assert m[:3]==([0,4,30] if pbw_degree==29 else [0,1,8])
    counts=[sum(m[:j]) for j in range(1,stop+int(stage is not None))]
    record=dict(schema=f'frozen-flat{pbw_degree}-ordinary-vector-cutoff-v2' if stage
                       else f'frozen-flat{pbw_degree}-ordinary-vector-cutoff-v1',
        pbw_degree=pbw_degree,
        bracket_rank_characteristic_zero=16,bracket_image_columns=columns,lower_symbol_raw_shape=list(A.shape),
        lower_symbol_rank_characteristic_zero=176,minor_prime=257,minor_rows=rows,minor_det=det,
        highest_weight=list(wt),gauge_parameter_multiplicities=m,
        exact_vector_image_dimensions_from_cutoff_one=counts,
        higher_momentum_gauge_parameters_excluded_by_metric_gradient=True,
        scope='Only the pure ordinary vector-source gauge intersection with the source momentum filtration. '
        'No rank of the full literal kernel or independent matter gauge arrow asserted.',
        fixture_sha256=sh(fixture),gauge_receipt_sha256=sh(gauge))
    if stage is not None:record.update(check_radical_tail(fixture,stage,wt,pbw_degree))
    put(report,record)
    print('rank',A.shape[1],'det mod 257',det,'cutoffs starting at one',counts)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('fixture','gauge','report'):p.add_argument(k,type=Path)
    p.add_argument('--stage',type=Path)
    p.add_argument('--pbw-degree',type=int,choices=(28,29),default=29)
    run(**vars(p.parse_args()))
