#!/usr/bin/env python3
"""Independent exact arithmetic check of the 100-row modular carry."""
from pathlib import Path
import json
import sys
import numpy as np

from p05_full32_metric_d9_panel92_95_weyl_roster import A,P,Q,J,d9,sha,context


def main(f,c):
    d=A.load(f)
    p=d9('panel96_99_weyl_roster_tail')
    assert d['parent']==sha(p) and d['carry']==sha(c)
    q=A.load(p)
    assert q['projected_rank']==q['augmented_rank']==4
    assert q['preserved_capped_routes'][0]['stage'][1]=='42111'
    words,y,rows,wr,tops,piv,raw,R,E,U,T,L,W,C,rho=context(c,96)
    D=np.array(d['new_raw_lower'],dtype=np.int64)
    X=np.array(d['new_raw_top'],dtype=np.int64)
    t=np.array(d['new_top_coefficients'],dtype=np.int64)
    assert np.array_equal(U@t%P,X)
    V=W@(D-R@t)%P
    assert V.tolist()==d['projected_matrix']==q['projected_matrix'] and J.determinant(V,P)==22458
    assert vlist(d['independent_ids'])==vlist(q['pivot_ids'])
    ss=[]
    for n,unit in enumerate((29951,51268,9337,5055),1):
        r=d['checked_natural_prefixes'][n-1]
        ks=[d['independent_ids'].index(j) for j in r['new_ids']]
        G=np.block([[U,U@T%P,X[:,ks]],[R[:54+n],E[:54+n],D[:54+n,ks]]])
        z=np.array(r['coefficients'],dtype=np.int64)
        assert J.determinant(G,P)==unit==r['unit']
        assert np.array_equal(G@z%P,y[:96+n]) and (G@z%P).tolist()==r['literal_product']
        ss.append(dict(length=96+n,unit=unit,new_coefficients=z[-n:].tolist()))
    assert ss[-1]['new_coefficients']==[23510,40862,61251,9029]
    assert np.array_equal(V@np.array(ss[-1]['new_coefficients'])%P,rho)
    c0=d['literal_natural100_carry']
    r={tuple(k):v for k,v in c0['raw_cache']}
    for k in tops+piv:assert r[k]==raw[k]
    assert d['verified_all_100_common_product']==c0['verified_product']==y[:100].tolist()
    mv=[t['charged'] for g in d['new_literal_groups'] for k in ('upper','lower') for t in g[k] if 'charged'in t]
    assert max(mv)<=Q.CAP
    print(json.dumps(dict(schema='p05-d9-natural100-literal-audit-v1',prime=P,projected_receipt=sha(p),
        literal_receipt=sha(f),old_natural_unit96=16026,natural_unit100=5055,checked_prefixes=ss,
        literal_common_substitution_0_99_verified=True,old_384_crosses_preserved=True,
        projected_ids=d['independent_ids'],projected_matrix=V.tolist(),projected_determinant=22458,
        capped_unread_42111=q['preserved_capped_routes'],largest_literal_charged=max(mv)),
        sort_keys=True,indent=2))


def vlist(a):
    return list(map(tuple,a))


if __name__=='__main__':
    main(Path(sys.argv[1]),Path(sys.argv[2]))
