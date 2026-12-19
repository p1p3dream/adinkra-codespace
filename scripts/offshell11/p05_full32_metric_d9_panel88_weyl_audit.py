#!/usr/bin/env python3
"""Replay only the literal carry arithmetic and the sealed two-residual test."""
from pathlib import Path
import json
import sys
import numpy as np

from p05_full32_metric_d9_panel81_weyl_crosses import A,Q,P,J,inputs
from p05_full32_metric_d9_panel83_grouped_cache import d9,sha


def main(f):
    r=A.load(f)
    p=d9('panel86_87_weyl_next')
    v=A.load(p)
    assert r['parent']==sha(p) and r['literal_full_substitution']
    assert v['projected_rank']==v['augmented_rank']==2 and v['control_cached_copy1_matched']
    w=np.array(v['projected_matrix'],dtype=np.int64)
    assert w.tolist()==[[37956,33042],[13704,30944]]
    z=J.determinant(w,P)
    assert z==54602 and 55898*z%P==43374
    U=np.array(r['top_matrix'],dtype=np.int64)
    T=np.array(r['tau'],dtype=np.int64)
    tops=list(map(tuple,r['top_ids'])); piv=list(map(tuple,r['kernel_ids']))
    raw={tuple(k):c for k,c in r['raw_cache']}
    R=np.array([raw[k] for k in tops],dtype=np.int64).T
    B=np.array([raw[k] for k in piv],dtype=np.int64).T
    X=np.block([[U,U@T%P],[R,B]])
    K=(B-R@T)%P
    assert K.tolist()==r['corrected_kernel']
    assert X.shape==(88,88)
    _,y=inputs()
    report={}
    for n,u,cc in ((87,28987,[26413]),(88,43374,[54164,15939])):
        a=r[f'natural{n}']
        x=np.array(a['coefficients'],dtype=np.int64)
        X0=X[:n,:n]
        assert J.determinant(X0,P)==u==a['unit']
        yy=X0@x%P
        assert yy.tolist()==a['product']==y[:n].tolist() and x[-len(cc):].tolist()==cc
        report[str(n)]=dict(unit=u,coefficients_new=cc,rows=[0,n-1],entire_literal_same_target_substitution=True)
    L=K[44:,:44]@Q.T.inverse(K[:44,:44])%P
    assert np.array_equal((K[44:,44:]-L@K[:44,44:])%P,w)
    assert (w@report['88']['coefficients_new']%P).tolist()==[60528,15896]
    mv=[]
    for g in r['read_groups']:
        for a in g['upper']+g['lower']:
            if 'charged' in a:mv.append(a['charged'])
    assert max(mv)<=Q.CAP
    print(json.dumps(dict(schema='p05-d9-natural88-literal-audit-v1',prime=P,materialized_receipt=sha(f),
        folded_receipt=sha(p),old_natural_unit86=55898,pivot_ids=v['pivot_ids'],projected_matrix=w.tolist(),
        projected_rank=2,augmented_rank=2,verified_prefixes=report,
        largest_independent_literal_charge=max(mv),prior_86_and_original_crosses_not_replayed=True),
        indent=2,sort_keys=True))


if __name__=='__main__':
    main(Path(sys.argv[1]))
