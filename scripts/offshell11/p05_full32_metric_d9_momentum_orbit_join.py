#!/usr/bin/env python3
"""Extend the common top-kernel chart by one unjoined signed orbit block."""
from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path
from time import monotonic
import json

import numpy as np

import p05_full32_metric_d9_momentum_orbits as O
import p05_full32_metric_d9_momentum_scalar_gauges as Q
import p05_full32_metric_d9_momentum_tensor_gauges as S
from p05_full32_metric_d9_momentum_transpose_d2 import left_transpose
from p05_full32_metric_b8_scalar_seal import determinant
from p05_full32_metric_b8_traceless_shapovalov import read_highs

A,W=O.A,O.W
P=Q.P
WORDS=[O.CONTROL+(20,22),O.CONTROL+(24,26)]
ROW_IDS=[0,1,2,3,5,6]
OLD_PIVOTS=(0,1,2,3,5,6)
ZERO_SHA='1a949d66d89680a13f9633a3b783b3df6ac50a46a6d319df3d000555d7f9da93'


def promoted_column(words):
    G,C=A.literal_clifford()
    rad=(1<<16)-1
    a = {16:W.ONE,18:W.II}
    def row(v,i):
        if i:return W.lin([W.one(c) for c in v[20]])
        return W.lin([(int(v[16,j]),int(v[18,j])) for j in range(32)])
    U={}
    for i,j in combinations(range(2,11),2):
        for k in range(3):
            x,y,z=({m:b for m,b in row(t,k==n).items() if m&rad==m}
                   for n,t in enumerate((C@G[i],C@G[j],C@G[i]@G[j])))
            for mask,c in W.wedge(W.wedge(x,y),z).items():W.push(U,mask,c)
    K={W.mask((i,j)):W.one(C[i,j]) for i,j in combinations(range(32),2) if C[i,j]}
    out=W.wedge(W.wedge(K,K),W.wedge(W.interior(a,K),U))
    return [W.sm(3,out.get(W.mask(q),W.ZERO)) for q in words]


def reads(F,plan,E,R,pp,right_function,limit):
    rr,pf=right_function(F,plan,R,pp,limit)
    work=pf['moves']
    rows=[[],[]]
    exterior=[]
    for k in range(2):
        subset={j:{p:c for p,c in d.items() if pp[p][0]==k} for j,d in rr.items()}
        subset={j:d for j,d in subset.items() if d}
        rr0,p=left_transpose(F,plan,E,pp,subset,limit-work)
        rows[k]=rr0
        work+=p['moves']
        exterior.append(p)
    return list(map(list,zip(*rows,strict=True))), dict(right=pf,left=exterior,total_moves=work)


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('scalar_receipt',type=Path)
    ap.add_argument('zero_receipt',type=Path)
    ap.add_argument('out',type=Path)
    args=ap.parse_args()
    start=monotonic()
    old=A.load(O.D/'p05_full32_metric_d9_momentum_block-20261203.json')
    assert W.digest(args.scalar_receipt)==old['gauge_receipt']
    assert W.digest(args.zero_receipt)==ZERO_SHA
    y=A.check_rhs(args.zero_receipt)
    assert len(y)==91 and not any(c!=W.ZERO for c in y.values())
    saved=old['gauge_representative_columns']
    assert old['gauge_minor']['rows']==ROW_IDS and tuple(old['gauge_minor']['cols'])==OLD_PIVOTS
    bare=promoted_column(WORDS)
    leads={0:[A.residue(v) for v in bare]}
    selected=[]
    entries=[(f'gauge:{i}',list(saved[i])) for i in range(len(saved))]
    prec=A.load(args.scalar_receipt)
    positions={}
    i=1
    for x in prec:
        for z in x.get('columns',[]):
            positions[(tuple(x['h']),x['projector'],*z['pair'])]=i
            assert saved[i]==z['values']
            i+=1
    assert i==17
    F=Q.B.Frame()
    pp={s:Q.packets(F,s=='active',words=WORDS) for s in ('active','radical')}
    def check(stage):
        nonlocal selected
        keys=sorted(leads)
        N=np.array([[saved[i][k] for k in ROW_IDS]+leads[i] for i in keys],dtype=np.int64).T
        pr=Q.B.minor(N)
        pr['column_ids']=[keys[k] for k in pr['cols']]
        nine=determinant(N[np.ix_(pr['rows'],pr['cols'])],P)
        assert nine==pr['determinant']
        out=dict(schema='p05-momentum-signed-orbit-common-lift-v1',new_words=WORDS,
                 authenticated_91_zero_target=W.digest(args.zero_receipt),
                 old_minor_rows=ROW_IDS,old_48=O.BLOCK_SHA,old_D2=O.D2_SHA,
                 old_pivot_cols=OLD_PIVOTS,explicit_gauge_gaussian=bare,
                 evaluated_columns=keys,gauge_columns=N.T.tolist(),gauge_minor=pr,
                 known_records=selected,stage=stage,no_old_rows_replayed=True,
                 joint_unit=8949*nine%P if pr['rank']==8 else None,
                 common_projection_fit=pr['rank']==8,seconds=monotonic()-start)
        args.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        print(stage,len(keys),pr['rank'],pr['column_ids'],flush=True)
        return pr['rank']==8
    check('explicit new reads')
    inv={tuple(g['highest_weight']):g['stats'] for g in Q.DATA['modular_top']['scalar_top_blocks']}
    order=[((2,2,2,2,2),'active'),((2,2,2,2,2),'radical'),
           ((2,2,2,1,1),'active'),((2,2,1,1,1),'active'),
           ((2,2,1,0,0),'active'),((2,2,1,0,0),'radical'),
           ((2,2,0,0,0),'active'),((2,2,0,0,0),'radical'),
           ((2,1,1,1,1),'active'),((2,1,1,1,1),'radical'),
           ((2,2,2,1,1),'radical')]
    for h,s in order:
        work=0
        f=inv[h]
        try:
            e,eh=Q.high(F,h,'E',f['highest_exterior'])
            r,rh=Q.high(F,h,'R',f['highest_polynomial_spectator'])
            packets=pp[s]
            plan=Q.FactoredPlan(F,h,{q[2] for q in packets})
            for j,b in enumerate(r):
                sub=[(k,x) for k,x in enumerate(e) if (h,s,k,j) in positions]
                if not sub:continue
                v,stats=reads(F,plan,[c for k,c in sub],b,packets,Q.scalar_right,Q.CAP-work)
                work+=stats['total_moves']
                for (k,c),u in zip(sub,v,strict=True):
                    n=positions[h,s,k,j]
                    leads[n]=u
                selected.append(dict(highest=h,projector=s,right=j,ids=[positions[h,s,k,j] for k,c in sub],
                                     E_hash=eh,R_hash=rh,stats=stats))
                if check([h,s,j]):
                    return
        except RuntimeError as exc:
            selected.append(dict(highest=h,projector=s,blocker=repr(exc)))
            check([h,s,'blocked'])
    # The previous compact symmetric-traceless 22000 H gauge columns were
    # evaluated on the saved block. Only their two new rows are read here.
    H=(2,2,0,0,0);f=next(q['proof'] for q in A.load(O.D/
        'p05_full32_metric_b8_traceless_block-20261203.json')['blocks'] if q['weight']=='22000')
    loc=Path('/tmp/p05_metric_b8_s2_22000b_20261203/22000')
    E,R=read_highs(loc,H,F,f)
    p0=pp['active']+pp['radical']
    plan=Q.FactoredPlan(F,H,{q[2] for q in p0})
    try:
        v,stats=reads(F,plan,E,R[0],p0,S.full_right,Q.CAP)
        assert len(v)==2
        leads[17],leads[18]=v
        selected.append(dict(highest=H,projector='full',right=0,ids=[17,18],stats=stats))
    except RuntimeError as exc:
        selected.append(dict(highest=H,projector='full',blocker=repr(exc)))
    check('all archived gauges with joint old reads')


if __name__=='__main__':
    main()
