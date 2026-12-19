#!/usr/bin/env python3
"""Exact arithmetic verification of the two new natural prefix minors."""
from pathlib import Path
import json
import sys
import numpy as np

from p05_full32_metric_d9_panel81_weyl_crosses import A,B,N,P,Q,J,inputs,DOC
from p05_full32_metric_d9_panel83_grouped_cache import d9,sha
from p05_full32_metric_d9_panel84_87_weyl_lift import PARENT


def main(f,b):
    q=A.load(f)
    assert q['carry']==sha(b) and q['parent']==PARENT
    d=A.load(b)
    s=d9('row84_weyl_functional')
    assert sha(s)==PARENT
    s0=A.load(s)
    assert s0['cached_selected_control_matched'] and s0['control_cached_selected_copy']['expected_shared_adjoint_read']==27035
    assert s0['stages'][0]['corrected_row84']==[0,0]
    old=d9('panel84_87_grouped_resume')
    a=A.load(old)
    assert a['carry']==sha(b)
    tops=list(map(tuple,d['top_ids'])); piv=list(map(tuple,d['kernel_ids']))
    c={tuple(k):v[:] for k,v in d['raw_cache']}
    for k,ee in a['rows84_87_cache']:c[tuple(k)].extend(ee)
    U=np.array(d['top_matrix'],dtype=np.int64)
    T=np.array(d['tau'],dtype=np.int64)
    R=np.array([c[k] for k in tops],dtype=np.int64).T
    E=np.array([c[k] for k in piv],dtype=np.int64).T
    D=np.array(q['new_raw_lower'],dtype=np.int64)
    Ta=np.array(q['new_raw_upper'],dtype=np.int64)
    Ti=np.array(q['new_top_coefficients'],dtype=np.int64)
    assert np.array_equal(U@Ti%P,Ta)
    L=np.array(a['prefix_eliminator'],dtype=np.int64)
    W=np.column_stack((-L,np.eye(4,dtype=np.int64)))%P
    assert not (W@(E-R@T)%P).any()
    V=W@(D-R@Ti)%P
    assert V.tolist()==q['projected_matrix']==[[47479,4899],[14886,35966],[44699,17092],[13787,26691]]
    r=np.array(a['projected_target'],dtype=np.int64)
    assert r.tolist()==q['tested_target']==[38958,26910,20416,17995]
    assert (Q.B.minor(V)['rank'],Q.B.minor(np.column_stack((V,r)))['rank'])==(2,3)
    _,y=inputs()
    refs=[]
    for k,u in ((1,49189),(2,55898)):
        v=q[f'natural{84+k}']
        X=np.block([[U,U@T%P,Ta[:,:k]],[R[:42+k],E[:42+k],D[:42+k,:k]]])
        coeff=np.array(v['coefficients'],dtype=np.int64)
        assert J.determinant(X,P)==v['unit']==u
        assert np.array_equal(X@coeff%P,y[:84+k])
        refs.append(dict(rows=[0,83+k],determinant=u,native_new_coefficients=coeff[-k:].tolist(),
                         literal_substitution_verified=True))
    C=np.block([[U,U@T%P,Ta],[R,E,D]])
    cc=np.array(q['natural86']['coefficients'],dtype=np.int64)
    rem=(y[:88]-C@cc)%P
    assert rem[:86].tolist()==[0]*86
    assert rem[86:].tolist()==[60528,15896]
    l=np.array(q['separator']['weights'],dtype=np.int64)
    assert not (l@V%P).any() and l@r%P==60528
    print(json.dumps(dict(schema='p05-d9-weyl42000-natural-86-audit-v1',prime=P,row_order=q['row_order'],
        initial_read=PARENT,lift_receipt=sha(f),carry=sha(b),native_direct_ids=q['ids'],projected_matrix=V.tolist(),
        projected_rank=2,augmented_rank=3,remaining_separator=q['separator'],verified_prefixes=refs,
        new_target_residual=dict(rows=[86,87],values=rem[86:].tolist()),
        old_336_cross_cells_untouched=True,no_modular_88_fit_in_tested_span=True,no_rank_ceiling=True),
        indent=2,sort_keys=True))


if __name__=='__main__':
    main(Path(sys.argv[1]),Path(sys.argv[2]))
