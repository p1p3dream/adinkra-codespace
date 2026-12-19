#!/usr/bin/env python3
"""Stage exact cyclic-anchor inputs for one pure PBW30 gauge family."""
import argparse
from collections import defaultdict
from itertools import combinations,combinations_with_replacement
from math import gcd
from pathlib import Path

import numpy as np

from classify_frozen_flat30_quadratic import old_order,ordered
from run_frozen_flat_top_leading import load,put,sh
from stage_frozen_Maxwell_anchor_relations import exact_actions,stage
from stage_frozen_Maxwell_B5_endpoint import POS,root_matrices
from stage_frozen_Maxwell_top_intertwiners import FULL,action_basis
from stage_frozen_Maxwell_weighted_rows import halves,stage_coords,sumw

P=8


def donor_checks(cl,case,maximum,lower):
    _,d=root_matrices(cl); roots=dict(zip(POS,d,strict=True))
    _,rr=exact_actions(cl,[3,1,0,2,4])
    n=0
    for j,(alpha,_,_) in enumerate(rr):
        ep=roots[alpha] if alpha in roots else roots[tuple(-a for a in alpha)][::-1]
        for side,(sp,vec,_) in enumerate(ep):
            for d in range(maximum+1):
                Z={((P,)*d,tuple(I),s,t):v for I,s,t,v in case}
                for _ in range((d+1 if j==0 else 1) if side==0 else lower[j]):
                    R=defaultdict(int)
                    for (ps,I,s,t),v in Z.items():
                        for l,k in enumerate(ps):
                            for r,c in vec[k].items():
                                w=tuple(sorted((*ps[:l],r,*ps[l+1:])))
                                R[w,I,s,t]+=c*v
                        for l,k in enumerate(I):
                            for r,c in vec[k].items():
                                w=(*I[:l],r,*I[l+1:])
                                if len(set(w))!=3:continue
                                q,z=ordered(w); R[ps,z,s,t]+=q*c*v
                        for a,c in sp[s].items():
                            if a!=t:
                                q,(b,u)=ordered((a,t));R[ps,I,b,u]+=q*c*v
                        for a,c in sp[t].items():
                            if s!=a:
                                q,(b,u)=ordered((s,a));R[ps,I,b,u]+=q*c*v
                    Z={key:val for key,val in R.items() if val}
                assert not Z,(alpha,side,d)
                n+=1
    return n


def target(cl,spin,V,forms,case):
    G=V.T@np.diag([-1]+[1]*10)@V
    assert not G.imag.any()
    C=np.zeros((32,32),dtype=np.complex128)
    for j,(i,c) in enumerate(cl['C_inverse_columns']):C[i,j]=-c
    D=spin.T@C@spin
    assert not D.imag.any() and np.array_equal(D.real,D.real.round())
    assert np.all(np.count_nonzero(D,axis=0)==1)
    D=D.real.astype(np.int64); nz=D[D!=0]; dd=gcd(*map(int,nz)); D//=dd
    Z=defaultdict(int)
    for I,s,t,v in case:
        a=int(np.flatnonzero(D[:,s])[0]);b=int(np.flatnonzero(D[:,t])[0])
        q,(x,y)=ordered((a,b))
        w=FULL^(1<<x)^(1<<y)
        cs=((-1)**(x+y-1))*q*int(D[a,s])*int(D[b,t])*v
        for j,k in enumerate(I):
            z=I[:j]+I[j+1:]
            if P in z or not G[P,k]:continue
            e,F=ordered((P,*z))
            lo=-1 if 0 in F else 1
            Z[w,forms.index(F)]+=e*lo*((-1)**j)*int(G[P,k].real)*cs
    assert any(Z.values())
    return {k:v for k,v in Z.items() if v}


def run(fixture,classification,inventory,out,maximum,leading_only_layout,reuse_anchor=None,
        minimum_source_degree=0,signed_coo=False):
    out.mkdir(parents=True,exist_ok=True)
    cl=load(fixture); Q=load(classification); assert Q['fixture_sha256']==sh(fixture)
    P0=load(inventory)['packets'][0]
    lam=tuple(P0['doubled_generator_highest_weight']); gen=old_order(lam)
    D=next(w for w in Q['decomposition'] if tuple(w['highest_weight'])==lam)
    assert D['strict_multiplicity']==1
    H=D['null_component_generators'][0]
    E=(1+(lam[0]-lam[1])//2,1+(lam[1]-lam[2])//2,
       1+(lam[2]-lam[3])//2,1+(lam[3]-lam[4])//2,1+lam[4])
    count=donor_checks(cl,H,maximum,E) if reuse_anchor is None else None
    sw,vw,hw,_,spin,V,_=action_basis(cl)
    assert tuple(vw[P])==(0,0,0,-2,0)
    pencil=halves(sw,16)
    forms=tuple(combinations(range(11),3))
    chart=tuple((a,b) for a,b in combinations_with_replacement(range(11),2) if P not in (a,b))
    f3=[sumw(vw,z) for z in forms]; hm=[sumw(vw,z) for z in chart]
    T=target(cl,spin,V,forms,H)
    rows={}
    for r in range(30 if leading_only_layout else 0,33,2):
        b=min(r,32-r)
        A=(stage_coords(pencil,f3,r,(34-r)//2,gen) if (gen[3]+r-34)>=-b-2
           else np.zeros((0,2),dtype=np.uint32))
        M=(stage_coords(pencil,hm,r,(32-r)//2,gen) if (gen[3]+r-32)>=-b
           else np.zeros((0,2),dtype=np.uint32))
        if r==30:assert set(T)<=set(map(tuple,A.tolist()))
        if len(A):
            rows[f'A{r}']=A
            if r==30:rows[f'rhs_A{r}']=np.array([[T.get(tuple(k),0),0] for k in A.tolist()],dtype=np.int64)
        if len(M):rows[f'Metric{r}']=M
    lut=out/'flat-top-layout.npz'
    np.savez_compressed(lut,**rows,forms=np.asarray(forms,dtype=np.int16),
                        metric_chart_fields=np.asarray(chart,dtype=np.int16))
    cases=[]
    if reuse_anchor is not None:
        import shutil
        a=reuse_anchor/'layout.json'; b=reuse_anchor/'exact-leading-sources.json'
        h=load(a); s=load(b)
        assert tuple(h['highest_weight'])==lam and h['maximum_source_momentum_degree']==maximum
        assert h.get('minimum_source_momentum_degree',0)==minimum_source_degree
        assert h['clifford_sha256']==sh(fixture) and h['classification_sha256']==sh(classification)
        assert h['inventory_sha256']==sh(inventory) and h['donor_lower_powers']==list(E)
        x=reuse_anchor/'exact-leading-sources.npz'
        assert s['layout_sha256']==sh(a) and s['source_sha256']==sh(x)
        shutil.copy2(x,out)
        cases=h['leading_source_anchor_cases']
        count=h['symbolic_donor_root_power_annihilators_checked']
    else:
        _,roots=exact_actions(cl,[3,1,0,2,4])
        for carrier in P0['carriers']:
            scalar=carrier['field']=='scale'
            for B in carrier['grades']:
                d,r=B['momentum_degree'],B['exterior_degree']
                if not minimum_source_degree<=d<=maximum or not B['hom_dimension']:continue
                name=f'scale{r}' if scalar else f'H{r}'
                K=stage_coords(pencil,[(0,)*5] if scalar else hw,r,d,gen)
                assert len(K)==B['open_pair_coordinates']
                C=out/(name+'-coordinates.bin');K.astype('<u4').tofile(C)
                info=stage(out/(name+'.coo'),[tuple(map(int,y)) for y in K],
                           np.zeros((len(K),0),dtype=np.int64),roots,d,scalar,False,donor_lower_powers=E,
                           signed_coo=out/(name+'.signed-coo') if signed_coo else None)
                cases.append(dict(name=name,momentum_degree=d,exterior_degree=r,scalar=scalar,
                            independent_Hom_dimension=B['hom_dimension'],source_coordinates_sha256=sh(C),**info))
    A={k:len(v) for k,v in rows.items() if k.startswith('A')}
    M={k:len(v) for k,v in rows.items() if k.startswith('M')}
    J=dict(schema='11d-pbw30-quadratic-flat-anchor-v1',pbw30_quadratic=True,spinor=False,
           leading_only_layout=leading_only_layout,highest_weight=lam,donor_dimension=D['irrep_dimension'],
           frame_source_weight=31,scale_source_weight=32,donor_lower_powers=E,
           maximum_source_momentum_degree=maximum,minimum_source_momentum_degree=minimum_source_degree,
           source_anchor_width=sum(z['independent_Hom_dimension'] for z in cases),
           covariant_source_width=P0['total_intertwiners'],clifford_sha256=sh(fixture),layout_sha256=sh(lut),
           inventory_sha256=sh(inventory),classification_sha256=sh(classification),donor_highest_vector=H,
           symbolic_donor_root_power_annihilators_checked=count,leading_source_anchor_cases=cases,
           target_row_sizes={**A,**M},A3_rows=sum(A.values()),metric_rows=sum(M.values()),
           normalized_rhs_convention='Raw covariant literal three-form with eta lowering on the geometric target.')
    put(out/'layout.json',J)
    if reuse_anchor is not None:
        s.update(layout_sha256=sh(out/'layout.json'),original_basis_receipt_sha256=sh(b))
        put(out/'exact-leading-sources.json',s)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('fixture','classification','inventory','out'):p.add_argument(k,type=Path)
    p.add_argument('--maximum',type=int,default=2)
    p.add_argument('--minimum-source-degree',type=int,default=0)
    p.add_argument('--signed-coo',action='store_true')
    p.add_argument('--leading-only-layout',action='store_true')
    p.add_argument('--reuse-anchor',type=Path)
    run(**vars(p.parse_args()))
