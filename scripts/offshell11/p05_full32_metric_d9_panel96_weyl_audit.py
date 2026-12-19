#!/usr/bin/env python3
"""Verify the native 41110 literal carry and recompute the four natural minors."""
from pathlib import Path
import json
import sys
import numpy as np

from p05_full32_metric_d9_panel92_95_weyl_roster import A,N,P,Q,J,d9,sha,context


def main(f,c):
    w=A.load(f)
    a=d9('panel92_95_weyl_roster')
    assert w['parent']==sha(a) and w['carry']==sha(c)
    v=A.load(a)
    assert v['projected_rank']==v['augmented_rank']==4
    assert [q['vector'] for q in v['tested'][:2]]==[[0]*4,[0]*4]
    words,y,rows,wr,tops,piv,raw,R,E,U,T,L,W,C,rho=context(c)
    B=np.array(w['new_raw_top'],dtype=np.int64)
    D=np.array(w['new_raw_lower'],dtype=np.int64)
    t=np.array(w['new_top_coefficients'],dtype=np.int64)
    assert np.array_equal(U@t%P,B)
    V=W@(D-R@t)%P
    assert V.tolist()==v['projected_matrix']==w['projected_matrix']
    assert J.determinant(V,P)==40495
    ids=[['weyl','41110',0,i] for i in range(4)]
    assert w['independent_ids']==ids and v['pivot_ids']==ids
    c0=w['literal_natural96_carry']
    q={tuple(k):vv for k,vv in c0['raw_cache']}
    for k in tops+piv:assert q[k]==raw[k]
    r=[]
    for i,u in enumerate((49995,17094,46815,16026),1):
        p=w['checked_natural_prefixes'][i-1]
        j=[ids.index(k) for k in p['new_ids']]
        X=np.block([[U,U@T%P,B[:,j]],[R[:50+i],E[:50+i],D[:50+i,j]]])
        z=np.array(p['coefficients'],dtype=np.int64)
        assert J.determinant(X,P)==p['unit']==u and p['length']==92+i
        assert np.array_equal(X@z%P,y[:92+i])
        assert (X@z%P).tolist()==p['literal_product']
        r.append(dict(length=92+i,unit=u,new_coefficients=z[-i:].tolist(),literal_substitution_verified=True))
    assert r[-1]['new_coefficients']==[48981,60908,56951,35481]
    assert (V@r[-1]['new_coefficients']%P).tolist()==rho.tolist()
    assert w['verified_all_96_common_product']==c0['verified_product']==y[:96].tolist()
    mv=[v['charged'] for g in w['new_literal_groups'] for h in ('upper','lower') for v in g[h] if 'charged' in v]
    assert max(mv)<=Q.CAP
    print(json.dumps(dict(schema='p05-d9-natural96-weyl-41110-audit-v1',prime=P,projected_source=sha(a),
        literal_carry=sha(f),old_natural_unit92=30757,natural_unit96=16026,target_residual=rho.tolist(),
        projected_matrix=V.tolist(),rank=4,augmented_rank=4,verified_substitution_0_95=True,
        verified_prefixes=r,old_cells_unchanged=368,highest_binding=v['new_bindings'][0],
        largest_literal_move_count=max(mv)),sort_keys=True,indent=2))


if __name__=='__main__':
    main(Path(sys.argv[1]),Path(sys.argv[2]))
