#!/usr/bin/env python3
"""Reconcile six missing q72 entries with their archived lower reads."""
from argparse import ArgumentParser
from ast import literal_eval
from pathlib import Path
import json

import numpy as np

from p05_full32_metric_d9_missing_q72 import (
    A,N,P,Q,alternative,old,load_fixed,fixed,IND,MATCH,OLD,AUD,A75,LAMBDA,SOURCE)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('ledger',type=Path)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    s=A.load(a.ledger)
    x,xa=alternative()
    f,_=old()
    tr,_,_=fixed()
    _,b,_,_=load_fixed()
    assert (s['anchor'],s['alt_audit'])==(OLD,AUD)
    assert s['unit75']==xa['alternate_unit_75']==A75
    assert s['final_target']==SOURCE
    M=np.asarray(f['reduced_functionals'][0],dtype=np.int64)
    assert M.tolist()==s['q72_functional']
    use=np.flatnonzero(M)
    assert list(map(int,use+42))==s['support']==[53,56,58,61,64,66,72]
    raw={tuple(k):v for k,v in b['raw_cache']}
    ids,ip,Tc,_=N.top_system()
    at={k:j for j,k in enumerate(ids)}
    top=[ids[j] for j in ip]
    def dot(k):
        u=raw.get(k)
        if u is not None and all(u[j] is not None for j in use):
            return int(M[use]@np.asarray([u[j] for j in use],dtype=np.int64)%P)
    prior={literal_eval(k):v for k,v in x['combined_ledger_records'].items()}
    lower={tuple((tuple(k),c) for k,c in v['terms']):v['values'] for v in tr['columns']}
    tested=[]
    for r,want in zip(s['cases'],[*[((k,1),) for k in IND],*MATCH],strict=True):
        args=tuple((tuple(k),c) for k,c in r['terms'])
        assert args==want and r['known_T']==0
        k=args[0][0]
        if len(args)==1:
            assert prior[k]['T']==0 and 'q72' not in prior[k]
        else:
            z=lower[args]
            assert (z['73'],z['75'])==(0,0) and '72' not in z
            assert args[1][1]==21843
        if 'blocker' in r:
            continue
        tz=sum((c*Tc[:,at[k]] for k,c in args),start=np.zeros(42,dtype=np.int64))%P
        unavailable=[j for j,t in enumerate(top) if dot(t) is None]
        assert r['cancelled_uncached_indices']==unavailable and not tz[unavailable].any()
        subst=[dict(id=list(top[j]),coefficient=int(tz[j]),q72=dot(top[j])) for j in np.flatnonzero(tz)]
        assert r['top_correction']==subst
        for rd,(k,c) in zip(r['raw_reads'],args,strict=True):
            assert rd['id']==list(k) and dot(k) is None
            assert len(rd['proof']['dual'])==1 and rd['proof']['combined_band_moves']<=Q.CAP
            assert not rd['proof']['control_left'] and rd['proof']['dual'][0]['peak']<=2_000_000
        v=(sum(z['raw']*c for z,(_,c) in zip(r['raw_reads'],args,strict=True))-
           sum(z['coefficient']*z['q72'] for z in subst))%P
        assert r['q72']==v and r['S']==-LAMBDA*v%P
        tested.append(dict(terms=r['terms'],q72=v,S=r['S']))
    out=dict(schema='p05-d9-missing-q72-audit-v1',ledger=N.W.digest(a.ledger),retained_unit=A75,
             exact_rows=list(range(75)),tested=tested,all_available_zero=all(v['S']==0 for v in tested),
             no_T_S_or_old_c_contraction=True,no_full_image_exclusion=True)
    if 'unit76' in s:
        assert s['unit76']==A75*s['final_entry']%P
        out['unit76']=s['unit76']
    a.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
