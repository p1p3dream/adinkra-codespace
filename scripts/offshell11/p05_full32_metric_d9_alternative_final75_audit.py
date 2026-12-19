#!/usr/bin/env python3
"""Independently replay the alternate 75-pivot fold from archived chart cells."""
from argparse import ArgumentParser
from pathlib import Path
import json

import numpy as np

from p05_full32_metric_d9_alternative_final75 import (
    A,N,P,Q,A0,A75,K73,X,Z,D,LAMBDA,SOURCE,AUG,V,P75,C,NEW,PIVOT,ONE,
    old,load_fixed,fixed,literal_file,inputs_fixed)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('ledger',type=Path)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    s=A.load(a.ledger)
    one,_=literal_file()
    fo,fa=old()
    tr,_ta,_=fixed()
    _,b,m,_=load_fixed()
    r72,_=inputs_fixed()
    assert s['anchor']==ONE and s['old_expensive_c']==list(PIVOT) and s['old_expensive_c_untouched']
    W=np.asarray(fo['reduced_functionals'],dtype=np.int64)
    U=W[0];T=(W[3]-D*W[1])%P
    S=(T-LAMBDA*U)%P
    assert s['s_functional']==S.tolist()
    assert np.array_equal(np.asarray(s['alt_pivot_vs']),[X,Z])
    assert Z-LAMBDA*X==int((Z-LAMBDA*X)//P)*P
    assert s['alt_pivot_g']==[0,K73,0]
    assert s['pre_31111_unit']==fa['subset_unit']==A0 and s['retained_unit']==A75==A0*X*K73%P
    sign=lambda seq:(-1)**sum(q>r for j,q in enumerate(seq) for r in seq[j+1:])
    assert s['selected_row_order']==[*range(72),74,72,73]
    assert s['full_row_order']==[*range(72),74,72,73,75]
    assert sign(s['selected_row_order'])==s['sign75']==sign(s['full_row_order'])==s['sign76']==1
    assert s['selected_span_target_residue']==SOURCE==(61154-D*64740-LAMBDA*61550)%P
    assert s['selected_span_augmented_unit']==AUG==A75*SOURCE%P
    ids,ip,Tc,_=N.top_system()
    loc={k:i for i,k in enumerate(ids)}
    top=[ids[j] for j in ip]
    ar={tuple(k):v for k,v in b['raw_cache']}
    tau=lambda k: Tc[:,loc[k]] if len(k)<5 else np.zeros(42,dtype=np.int64)
    def dot(w,k):
        r=ar.get(k);use=np.flatnonzero(w)
        if r is not None and all(r[i] is not None for i in use):
            return int(w[use]@np.asarray([r[i] for i in use],dtype=np.int64)%P)
    def project(w,k):
        t=dot(w,k)
        z=[(int(tau(k)[j]),dot(w,top[j])) for j in np.flatnonzero(tau(k))]
        if t is not None and all(y is not None for x,y in z):
            return (t-sum(x*y for x,y in z))%P
    ctl=s['raw_corrected_control']
    assert ctl['id']==list(C) and ctl['raw']==dot(S,C)==35504 and ctl['corrected']==project(S,C)==0
    assert ctl['top_correction']==[dict(id=list(top[i]),coefficient=int(tau(C)[i]),folded=dot(S,top[i]))
                                    for i in np.flatnonzero(tau(C))]
    data={}
    def put(k,h,t):
        a=data.setdefault(k,{})
        for j,v in [('q72',h),('T',t)]:
            if v is not None:
                assert a.get(j,v)==v
                a[j]=v
    for k in ar:
        u,v=project(U,k),project(T,k)
        if u is not None or v is not None:
            put(k,u,v)
    for z in [*b['attempts'],*fo['attempts']]:
        if 'projected' in z:
            y=z['projected'];put(tuple(z['id']),y[0],(y[3]-D*y[1])%P)
    for z in r72['attempts']:
        if 'corrected' in z:put(tuple(z['id']),z['corrected'],None)
    for z in one['attempts']:
        put(tuple(z['id']),z.get('q72',{}).get('corrected'),z.get('T',{}).get('corrected'))
    co=[]
    for z in tr['columns']:
        y=z['values']
        d=(y['75']-D*y['73'])%P if all(j in y for j in ('75','73')) else None
        if len(z['terms'])==1 and z['terms'][0][1]==1:
            put(tuple(z['terms'][0][0]),y.get('72'),d)
        elif '72' in y and d is not None:
            co.append(dict(terms=z['terms'],q72=y['72'],T=d,S=(d-LAMBDA*y['72'])%P))
    ks={k for k,v in data.items() if {'q72','T'}==set(v)}
    assert ks=={tuple(x['id']) for x in s['read_pair_scan']} and co==s['combination_scan']
    for z in s['read_pair_scan']:
        k=tuple(z['id']);u=data[k]['q72'];v=data[k]['T']
        assert z['q72']==u and z['T']==v and z['S']==(v-LAMBDA*u)%P
    s0=[z['S'] for z in s['read_pair_scan']+s['combination_scan']]
    n=s.get('new_test')
    out=dict(schema='p05-d9-alternative-final75-audit-v1',ledger=N.W.digest(a.ledger),
             alternate_unit_75=A75,selected_span_augmented_unit=AUG,target_residue=SOURCE,
             sign75=1,sign76=1,archived_complete_pairs=len(ks),archived_complete_combinations=len(co),
             nonzero_archived_S=sum(bool(z) for z in s0),control_raw=35504,control_corrected=0,
             old_31111_c_untouched=True,no_full_rank_ceiling=True)
    if n:
        assert not any(s0) and n['id']==list(NEW)
        w=n['preparation']
        assert w['pre_moves']==sum(w['compression']['arithmetic_work'])+w['combine_moves']
        out.update(selected_copy=n['id'],pre_moves=w['pre_moves'])
        if 'right' in n:
            r=n['right']
            assert r['norm_inverse']==pow(n['norm'],-1,P)
            rem=Q.CAP-w['pre_moves']-r['moves']
            assert rem>=0 and n['abstract_gram_work']<=Q.CAP
            out.update(right_moves=r['moves'],norm_inverse=r['norm_inverse'],exterior_allowance=rem)
        if 'blocker' in n:
            out['blocker']=n['blocker']
        else:
            assert n['total_moves']==w['pre_moves']+n['right']['moves']+n['left']['moves']<=Q.CAP
            assert n['raw']==n['corrected']
            out['new_S']=n['corrected']
    if 'unit76' in s:
        assert s['unit76']==A75*s['rank_entry_76']%P and s['verified_natural_rows']==list(range(76))
        out['unit76']=s['unit76']
    a.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
