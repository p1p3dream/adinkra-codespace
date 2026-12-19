#!/usr/bin/env python3
"""Independent matrix and literal target audit for the 92-row extension."""
from pathlib import Path
import json
import sys
import numpy as np

from p05_full32_metric_d9_panel88_91_weyl_siblings import A,P,Q,J,d9,sha,context


def main(f,c):
    d=A.load(f)
    p=d9('panel88_91_weyl_siblings')
    assert d['parent']==sha(p) and d['carry']==sha(c)
    s=A.load(p)
    assert s['projected_rank']==s['augmented_rank']==4
    assert all(x['selected_control_verified_all_rows'] for x in s['groups'])
    words,y,rows,wr,tops,piv,raw,R,E,U,T,L,W,C,rho=context(c)
    V=np.array(d['projected_matrix'],dtype=np.int64)
    assert V.tolist()==s['projected_matrix']
    assert d['independent_ids']==s['pivot_ids']
    assert d['independent_ids']==[['weyl','42110',0,i] for i in range(2,6)]
    D=np.array(d['new_raw_lower'],dtype=np.int64)
    A0=np.array(d['new_raw_top'],dtype=np.int64)
    Ct=np.array(d['new_top_coefficients'],dtype=np.int64)
    assert np.array_equal(U@Ct%P,A0)
    assert np.array_equal(W@(D-R@Ct)%P,V)
    assert Q.B.minor(V)['rank']==Q.B.minor(np.column_stack((V,rho)))['rank']==4
    carry=d['literal_natural92_carry']
    saved={tuple(k):x for k,x in carry['raw_cache']}
    for k in tops+piv:
        assert raw[k]==saved[k]
    rr=[]
    for n,u in enumerate((42327,1210,5565,30757),1):
        b=d['checked_natural_prefixes'][n-1]
        assert b['length']==88+n and b['unit']==u
        k=[d['independent_ids'].index(key) for key in b['new_ids']]
        t=46+n
        X0=np.block([[U,U@T%P,A0[:,k]],[R[:t],E[:t],D[:t,k]]])
        x=np.array(b['coefficients'],dtype=np.int64)
        yy=X0@x%P
        assert J.determinant(X0,P)==u and (yy==y[:88+n]).all()
        assert yy.tolist()==b['literal_product']
        rr.append(dict(length=88+n,closed_interval=[0,87+n],determinant=u,
                       common_literal_substitution_verified=True,new_coefficients=x[-n:].tolist()))
    assert rr[-1]['new_coefficients']==[5086,448,32769,23340]
    assert (V@rr[-1]['new_coefficients']%P).tolist()==rho.tolist()
    assert d['verified_all_92_common_product']==y[:92].tolist()==carry['verified_product']
    gg=[]
    for g in d['new_literal_groups']:
        for k in ('upper','lower'):
            for v in g[k]:
                if 'charged' in v:gg.append(v['charged'])
    assert max(gg)<=Q.CAP
    print(json.dumps(dict(schema='p05-d9-natural92-weyl-siblings-audit-v1',prime=P,
        projected_receipt=sha(p),literal_receipt=sha(f),old_unit88=43374,verified_prefixes=rr,
        row_order=rows,old_dual_cells_unchanged=352,projected_rank=4,augmented_rank=4,
        projected_matrix=V.tolist(),pivots=d['independent_ids'],literal_92_product_equals_target=True,
        largest_literal_charge=max(gg),target_residual_prior=rho.tolist()),
        indent=2,sort_keys=True))


if __name__=='__main__':
    main(Path(sys.argv[1]),Path(sys.argv[2]))
