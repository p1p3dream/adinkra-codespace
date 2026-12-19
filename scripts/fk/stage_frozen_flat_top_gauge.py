#!/usr/bin/env python3
"""Stage the exact-shell pure top-volume strict flat three-form test."""
import argparse
from collections import defaultdict
from itertools import combinations,combinations_with_replacement
import json
from pathlib import Path

import numpy as np

from stage_frozen_Maxwell_anchor_relations import exact_actions,stage
from stage_frozen_Maxwell_B5_endpoint import POS,root_matrices
from stage_frozen_Maxwell_top_intertwiners import action_basis,gamma_matrices,FULL
from stage_frozen_Maxwell_weighted_rows import halves,stage_coords,sumw
from verify_descendant_prolongation_certificate import sha


GEN=(2,2,0,2,0)
MOMENTUM_INDEX=8


def emit(out,z):
    out.write_text(json.dumps(z,indent=2,sort_keys=True)+'\n')


def donor_word_check(cl,roots,maximum=2,spinor=False,spinor_multiple=False,
                     spinor_threeform=False):
    # Test the annihilators in the actual vector-matrix convention, not
    # by assuming that a coordinate permutation is an involution.
    _,data=root_matrices(cl)
    rootdata=dict(zip(POS,data,strict=True))
    count=0
    for j,(alpha,_,_) in enumerate(roots):
        alpha=tuple(alpha)
        U=rootdata[alpha] if alpha in rootdata else rootdata[tuple(-a for a in alpha)][::-1]
        for side,matrix in enumerate(U):
            V=matrix[1]
            for d in range(1,maximum+1):
                p=(MOMENTUM_INDEX,)*d
                B=((1,3,7,31) if spinor_threeform else (7,)*spinor_multiple+(31,)
                   if spinor_multiple else (31,) if spinor else (1,3,7))
                f={(p,B):1}
                lower=((1,1,2,1,2) if spinor_threeform else (1+spinor_multiple,1,1,1,2)
                       if spinor else (1,1,2,1,1))
                power=(d+1 if j==0 else 1) if side==0 else lower[j]
                for _ in range(power):
                    out=defaultdict(int)
                    for (x,y),a in f.items():
                        for i,k in enumerate(x):
                            for r,z in V[k].items():
                                X=tuple(sorted((*x[:i],r,*x[i+1:])))
                                out[X,y]+=z*a
                        if spinor_threeform:
                            for i,k in enumerate(y[:-1]):
                                for r,z in V[k].items():
                                    W=(*y[:i],r,*y[i+1:-1])
                                    if len(set(W))!=3: continue
                                    sg=(-1)**sum(a>b for j,a in enumerate(W) for b in W[j+1:])
                                    out[x,tuple(sorted(W))+(y[-1],)]+=a*z*sg
                            for r,z in matrix[0][y[-1]].items(): out[x,(*y[:-1],r)]+=a*z
                        elif spinor_multiple:
                            for i,k in enumerate(y[:-1]):
                                for r,z in V[k].items():
                                    Y=tuple(sorted((*y[:i],r,*y[i+1:-1])))+(y[-1],)
                                    out[x,Y]+=a*z
                            for r,z in matrix[0][y[-1]].items(): out[x,(*y[:-1],r)]+=a*z
                        elif spinor:
                            for r,z in matrix[0][y[0]].items(): out[x,(r,)]+=a*z
                        else:
                            for i,k in enumerate(y):
                                for r,z in V[k].items():
                                    Y=(*y[:i],r,*y[i+1:])
                                    if len(set(Y))==3:
                                        s=(-1)**sum(t>v for l,t in enumerate(Y) for v in Y[l+1:])
                                        out[x,tuple(sorted(Y))]+=a*z*s
                    f={k:v for k,v in out.items() if v}
                assert not f,(alpha,side,d,power)
                count+=1
    return count


def spinor_target(cl,sw,spin,V,gram,forms):
    # p wedge the form with coefficient i_{b}Omega32, where
    # b(x)=<x, gamma(p) gamma_2(dual form slots) chi_highest>.
    p=MOMENTUM_INDEX
    eta=np.diag([-1]+[1]*10)
    G=gamma_matrices(cl)*eta.diagonal()[:,None,None]
    C=np.zeros((32,32),dtype=np.complex128)
    for j,(i,c) in enumerate(cl['C_inverse_columns']): C[i,j]=-c
    assert np.array_equal(C,-C.T)
    assert all(np.array_equal(g.T@C,-C@g) for g in G)
    W=np.linalg.inv(gram)
    assert np.array_equal(W@gram,np.eye(11))
    g=np.einsum('ai,abc->ibc',V,G)
    gd=np.einsum('ai,abc->ibc',W,g)
    D=g[p]; chi=spin[:,31]
    assert sw[31]==(1,)*5 and not (D@D).any()
    rad=[j for j,s in enumerate(sw) if s[3]<0]
    assert not (D@spin[:,rad]).any()
    R=defaultdict(int)
    for a,b in combinations(range(11),2):
        if p in (a,b):continue
        z=D@((gd[a]@gd[b]-gd[b]@gd[a])@chi/2)
        assert not (D@z).any()
        y=spin.T@C@z
        assert not y[rad].any()
        sg=(-1)**((a<p)+(b<p))
        f=tuple(sorted((p,a,b)))
        for j,t in enumerate(y):
            if t:
                assert not t.imag and t.real%4096==0
                R[FULL^(1<<j),forms.index(f)]+=sg*(-1)**j*int(t.real//4096)
    assert len(R)==14
    contraction=defaultdict(int)
    for (m,k),v in R.items():
        for j,a in enumerate(forms[k]):
            n=gram[p,a]
            assert not n.imag and int(n.real)==n.real
            contraction[m,forms[k][:j]+forms[k][j+1:]]+=(-1)**j*int(n.real)*v
    assert not any(contraction.values())
    return R


def run(fixture,inventory,out,maximum=2,spinor=False,spinor_multiple=False,spinor_power=None,
        spinor_threeform=False,leading_only_layout=False):
    spinor_multiple=int(spinor_multiple) if spinor_power is None else spinor_power
    spinor=bool(spinor or spinor_multiple or spinor_threeform)
    out.mkdir(parents=True,exist_ok=True)
    cl=json.loads(fixture.read_bytes())
    sw,vw,hw,_,spin,V,_=action_basis(cl)
    gen=(3,3,1,3,1) if spinor_threeform else (1,1,1,1+2*spinor_multiple,1) if spinor else GEN
    assert tuple(vw[MOMENTUM_INDEX])==(0,0,0,-2,0)
    assert sumw(vw,(1,3,7))==GEN
    eta=np.diag([-1]+[1]*10)
    gram=V.T@eta@V
    assert (gram[8,1],gram[8,3],gram[8,7],gram[8,8])==(0,0,2,0)
    pencil=halves(sw,16)
    forms=tuple(combinations(range(11),3))
    f3=[sumw(vw,v) for v in forms]
    psi=[tuple(x+y for x,y in zip(v,s,strict=True)) for v in vw for s in sw]
    chart=tuple((a,b) for a,b in combinations_with_replacement(range(11),2) if MOMENTUM_INDEX not in (a,b))
    hwq=[sumw(vw,v) for v in chart]
    assert len(chart)==55
    rows={}
    floor=16+spinor-2*spinor_threeform
    if leading_only_layout:floor=32-spinor
    for r in range(floor,33,2):
        A=stage_coords(pencil,f3,r,(36-spinor-r)//2+spinor_multiple,gen)
        h=stage_coords(pencil,hwq,r,(34-spinor-r)//2+spinor_multiple,gen)
        if not spinor_threeform:
            assert all(MOMENTUM_INDEX in forms[int(v)] for _,v in A)
            assert all(all(s[3]>0 or int(mask)>>j&1 for j,s in enumerate(sw)) for mask,_ in A)
            assert all(all(s[3]>0 or int(mask)>>j&1 for j,s in enumerate(sw)) for mask,_ in h)
        if r==32:
            assert A.tolist()==[[FULL,forms.index((1,3,8))]]
        rows[f'A{r}']=A
        rows[f'Metric{r}']=h
    psi_nonzero_quotient=[]
    if not spinor_threeform:
        for r in range(17-spinor,33,2):
            X=stage_coords(pencil,psi,r,(37-spinor-r)//2+spinor_multiple,gen)
            assert not any(i//32!=MOMENTUM_INDEX for _,i in X)
            psi_nonzero_quotient.append(len(X))
    # Weight alone excludes every lower band: the minimum of the fourth
    # spin weight on Lambda^r is -min(r,32-r).
    for r in range(spinor,16,2):
        assert r-34 < -min(r,32-r)-2 and r-32 < -min(r,32-r)
    for r in range(1-spinor,17-spinor,2):
        assert r-35 < -min(r,32-r)-3
    if spinor:
        if spinor_threeform:
            C=np.zeros((32,32),dtype=np.complex128)
            for j,(i,c) in enumerate(cl['C_inverse_columns']): C[i,j]=-c
            pairing=spin.T@C@spin[:,31]
            assert np.flatnonzero(pairing).tolist()==[0] and sw[0]==(-1,)*5
            assert sumw(vw,(1,3,7))==(2,2,0,2,0)
            # The highest spin-form is v1+ wedge v2+ wedge v4+ tensor chi+.
            # Normalize contraction of the invariant spin volume by its dual.
            T={(FULL^1,forms.index((1,3,8))):2}
        else:
            T=spinor_target(cl,sw,spin,V,gram,forms)
        assert set(T)<=set(map(tuple,rows['A31'].tolist()))
        normalization=2**spinor_multiple
        # The raw literal bank returns a covariant three-form. T was built
        # in exterior powers of the vector representation, so lower all
        # three indices before using its Cartan coefficients as an RHS.
        rhs=[[normalization*int(T.get((m,k),0))*(-1 if 0 in forms[k] else 1),0]
             for m,k in rows['A31'].tolist()]
        if spinor_multiple:
            G=gamma_matrices(cl)
            assert not (np.einsum('a,aij->ij',V[:,7],G)@spin[:,31]).any()
    else:
        rhs=[[2,0]]
    target=out/'flat-top-layout.npz'
    np.savez_compressed(target,**rows,forms=np.array(forms,dtype=np.int16),metric_chart_fields=np.array(chart,dtype=np.int16),
                        normalized_top_rhs=np.asarray(rhs,dtype=np.int64))
    P=json.loads(inventory.read_bytes())['packets']
    sector=('StrictFlatA3Spin31Threeform' if spinor_threeform else
            'StrictFlatA3Spin31FirstMultiple' if spinor_multiple==1 else
            f'StrictFlatA3Spin31Multiple{spinor_multiple}' if spinor_multiple else
            'StrictFlatA3Spin31' if spinor else 'StrictFlatA3Top')
    assert len(P)==1 and (P[0]['sector'],P[0]['packet'])==(sector,'flat-precursor')
    cases=[]
    _,roots=exact_actions(cl,[3,1,0,2,4])
    donor_checks=donor_word_check(cl,roots,maximum,spinor,spinor_multiple,spinor_threeform)
    lower=((1,1,2,1,2) if spinor_threeform else (1+spinor_multiple,1,1,1,2)
           if spinor else (1,1,2,1,1))
    for carrier in P[0]['carriers']:
        scalar=carrier['field']=='scale'
        for b in carrier['grades']:
            d,r=b['momentum_degree'],b['exterior_degree']
            if d>maximum or b['hom_dimension']==0:
                continue
            name=f'scale{r}' if scalar else f'H{r}'
            X=stage_coords(pencil,[(0,)*5] if scalar else hw,r,d,gen)
            assert len(X)==b['open_pair_coordinates']
            K=[tuple(map(int,x)) for x in X]
            assert len(K)==len(set(K))
            Z=stage(out/(name+'.coo'),K,np.zeros((len(K),0),dtype=np.int64),
                    roots,d,scalar,False,donor_lower_powers=lower)
            c=out/(name+'-coordinates.bin')
            X.astype('<u4').tofile(c)
            cases.append(dict(name=name,momentum_degree=d,exterior_degree=r,scalar=scalar,
                              independent_Hom_dimension=b['hom_dimension'],
                              source_coordinates_sha256=sha(c),**Z))
    count=sum(b['hom_dimension'] for c in P[0]['carriers'] for b in c['grades']
              if b['momentum_degree']<=maximum)
    assert sum(x['independent_Hom_dimension'] for x in cases)==count
    data=dict(schema='11d-full-null-pure-top-strict-flat-A3-literal-layout-v1',
              inventory_sha256=sha(inventory),clifford_sha256=sha(fixture),layout_sha256=sha(target),
              sector=sector,spinor=spinor,spinor_multiple=spinor_multiple,donor_lower_powers=lower,
              spinor_threeform=spinor_threeform,leading_only_layout=leading_only_layout,
              frame_source_weight=33-spinor+2*spinor_multiple,
              scale_source_weight=34-spinor+2*spinor_multiple,covariant_source_width=P[0]['total_intertwiners'],
              normalized_top_rhs_nonzero=sum(bool(r[0] or r[1]) for r in rhs),
              normalized_rhs_convention='raw covariant literal three-form; lower the vector target with eta',
              A3_rows=sum(len(v) for k,v in rows.items() if k.startswith('A')),
              metric_rows=sum(len(v) for k,v in rows.items() if k.startswith('M')),
              target_row_sizes={k:len(v) for k,v in rows.items()},psi_gradient_only_rows_by_grade=psi_nonzero_quotient,
              ordinary_matter_curvatures_automatic_zero=not spinor_threeform,
              symbolic_donor_root_power_annihilators_checked=donor_checks,
              maximum_source_momentum_degree=maximum, source_anchor_width=count,
              leading_source_anchor_cases=cases,
              scope='Full literal row layout. Root matrices are staged only up to the declared source momentum degree.')
    emit(out/'layout.json',data)
    print(json.dumps({k:data[k] for k in ('covariant_source_width','A3_rows','metric_rows','target_row_sizes')},sort_keys=True),flush=True)


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('fixture','inventory','out'):a.add_argument(k,type=Path)
    a.add_argument('--maximum',type=int,choices=range(1,21),default=2)
    mode=a.add_mutually_exclusive_group()
    mode.add_argument('--spinor',action='store_true')
    mode.add_argument('--spinor-multiple',action='store_true')
    mode.add_argument('--spinor-power',type=int,choices=range(1,18))
    mode.add_argument('--spinor-threeform',action='store_true')
    a.add_argument('--leading-only-layout',action='store_true')
    run(**vars(a.parse_args()))
