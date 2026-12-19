#!/usr/bin/env python3
"""Check archived folding and the last Schur direction without replaying descendants."""
from argparse import ArgumentParser
from pathlib import Path
import json

import numpy as np

from p05_full32_metric_d9_single_transverse75 import (
    A,J,N,P,Q,fixed,old,load_fixed,inputs_fixed,SLOPE,Y,C0,U75,ENTRY,P75,PIVOT)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('ledger',type=Path)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    s=A.load(a.ledger)
    tr,ta,pre=fixed()
    f,fa=old()
    _,b,m,_=load_fixed()
    q,qa=inputs_fixed()
    W=np.asarray(f['reduced_functionals'],dtype=np.int64)
    V=np.asarray(s['t_functional'],dtype=np.int64)
    H=np.asarray(s['q72_functional'],dtype=np.int64)
    assert np.array_equal(V,(W[3]-SLOPE*W[1])%P) and np.array_equal(H,W[0])
    assert s['direction_slope']==SLOPE and s['target_before_c']==(61154-SLOPE*64740)%P==Y
    assert qa['unit']==55194 and q['gains'][0]['modular_correction']==C0
    assert U75==s['retained_unit']==ta['certificates']['73']['natural_unit']
    z=next(row for row in tr['columns'] if row['terms']==[[list(P75),1]])
    assert (z['values']['75']-SLOPE*z['values']['73'])%P==z['values']['72']==0
    a0={tuple(k):v for k,v in b['raw_cache']}
    def dot(w,k):
        u=np.flatnonzero(w)
        return int(w[u]@np.asarray([a0[k][i] for i in u],dtype=np.int64)%P)
    ctrl=s['cached_fold']
    k=tuple(ctrl['id'])
    assert [dot(W[i],k) for i in (1,3)]==ctrl['cross_pair']==[0,35504] and dot(V,k)==ctrl['t']==35504
    def verify_work(w):
        p0=w['pre_moves']
        assert p0==sum(w['compression']['arithmetic_work'])+w['combine_moves']
        assert p0+w['right']['moves']+w['left']['moves']==w['total_moves']<=Q.CAP
        assert w['abstract_gram_work']<=Q.CAP and w['left']['peak']<=2_000_000
        if w['norm'] is not None:
            rr=w['right']
            assert pow(w['norm'],-1,P)==rr.get('norm_inverse',
                                                  pow(rr.get('full_highest_norm',1),-1,P))
    g,ip,Tc,_=N.top_system()
    top=[g[i] for i in ip]
    ix={k:i for i,k in enumerate(g)}
    c=s.get('T_of_31111')
    if c is not None:
        d=s['T_of_31111_proof']
        assert d['compression']['compressed_packet_digest']==pre['compressed_packet_digest']
        assert d['right']['norm_inverse']==52642
        verify_work(d)
        assert s['remaining_modular_target']==(Y-C0*c)%P
    else:
        assert 'initial_Tc_blocker' in s
        assert s['initial_Tc_preflight']['compression']['compressed_packet_digest']==pre['compressed_packet_digest']
    best=None
    for r in s['attempts']:
        key=tuple(r['id'])
        assert key not in (P75,PIVOT)
        tv=Tc[:,ix[key]] if len(key)<5 else np.zeros(42,dtype=np.int64)
        for axis,w in (('T',V),('q72',H)):
            if axis not in r:
                continue
            d=r[axis]
            verify_work(d['proof'])
            assert d['top_correction']==[dict(id=list(top[j]),coefficient=int(tv[j]),folded=dot(w,top[j]))
                                          for j in np.flatnonzero(tv)]
            assert (d['raw']-sum(q['coefficient']*q['folded'] for q in d['top_correction']))%P==d['corrected']
        if 'L' not in r:
            continue
        t=r['T']['corrected'];u=r['q72']['corrected']
        assert not u or c is not None
        v=(t-(c or 0)*u*pow(ENTRY,-1,P))%P
        assert v==r['L']
        if v:
            assert not best
            best=(key,v)
    out=dict(schema='p05-d9-single-transverse75-audit-v1',ledger=N.W.digest(a.ledger),retained_unit=U75,
             T_of_31111=c,first_T_of_31111_blocker=s.get('initial_Tc_blocker'),
             projected_target=s.get('remaining_modular_target'),completed_cases=len(s['attempts']),
             safety_scope='unit only, no modular zero exclusion',no_individual_crosses_inferred=True)
    if best is not None:
        assert s['full_76'] and s['new_column']==list(best[0]) and s['full_natural_unit']==U75*best[1]%P
        assert s['certified_rows']==list(range(76))
        out.update(natural_unit_76=s['full_natural_unit'],actual_pivot=list(best[0]),schur_entry=best[1])
    a.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
