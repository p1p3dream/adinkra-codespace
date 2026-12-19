#!/usr/bin/env python3
"""Audit the completed batch and derive two upper covectors for Weyl direct."""
from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
import json
import numpy as np

from p05_full32_metric_d9_panel83_grouped_cache import (
    DOC,A,B,N,Q,J,P,F,S,T,R83,d9,join,load,sha)


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('batch',type=Path)
    x=ap.parse_args()
    r=A.load(x.batch)
    assert r['parent']==R83
    _,_,_,W,rr,raw,_,_,K,ctl=load()
    cc=join(raw)
    assert cc==r['cache_history']
    assert r['initial_cells']==8220 and r['joined_cells']==8304
    ell=np.array(r['functional'],dtype=np.int64)
    assert not (ell@K%P).any() and ell@raw[tuple(ctl['id'])]%P==0
    p0=d9('panel80_matched','-ledger.json')
    p1=d9('panel81_three_rows','-ledger.json')
    assert A.load(p1)['retired_56_direct_two_form']
    retired={tuple(k) for k in A.load(p0)['archived_ids']}
    assert len(retired)==56 and all(k[0]==F and len(k)==4 for k in retired)
    available=[q for q in r['inventory'] if q['state']=='eligible' and tuple(q['id']) not in retired]
    stale=[q['id'] for q in r['inventory'] if q['state']=='eligible' and tuple(q['id']) in retired]
    assert len(stale)==23 and len(available)==142
    assert all(q['mode']!='direct' for q in available)
    assert all(c['value']==0 for c in r['complete']) and len(r['complete'])==14
    complete={tuple(q['id']) for q in r['complete']}
    assert all(tuple(q['id']) not in retired for q in r['complete'])
    groups=[]
    for x0 in r['executed']:
        g,= [y for y in r['groups'] if y['ids']==x0['ids']]
        a=x0['axis']
        assert a['literal_branch']['compared_nonzero']
        if x0['type']!=S:assert a['right_transpose']['sampled_literal_right_coefficients']>=128
        assert a['values']==[0]*len(g['ids'])
        groups.append(dict(ids=g['ids'],missing=g['missing'],charged=a['charged'],cap=r['cap'],
              proxy_shared=g['folded_cost_proxy'],proxy_separate=g['folded_cost_proxy']*len(g['ids']),
              shared_has_identical_missing_mask=True,independent_local_check=a['literal_branch'],
              literal_dots_sha256=a['literal_dot_table']))
    fp=DOC/'p05_full32_metric_b8_curvature_pilot-20261203.json'
    u=np.array(A.load(fp)['genuine_chart_square_in_natural_row_order'],dtype=np.int64)
    ids,ip,_,_=N.top_system()
    tops=[ids[i] for i in ip]
    assert J.determinant(u,P)==8949 and len(tops)==42
    use=np.flatnonzero(ell)
    vec=[raw.get(k,[None]*42) for k in tops]
    miss=[i for i,t in enumerate(vec) if any(t[j] is None for j in use)]
    assert len(miss)==1 and tops[miss[0]]==('weyl','40000',0,0)
    d=np.array([0 if i in miss else sum(int(ell[j])*v[j] for j in use)%P
                for i,v in enumerate(vec)],dtype=np.int64)
    row=np.eye(42,dtype=np.int64)[miss[0]]
    l=np.stack((row,d))@Q.T.inverse(u)%P
    assert np.array_equal(l@u%P,np.stack((row,d)))
    out=dict(schema='p05-d9-panel83-grouped-cache-audit-v1',prime=P,unit83=62750,target=34630,
        batch_sha256=sha(x.batch),confirmed_closed_direct_two_form=dict(
            count=len(retired),sources=[sha(p0),sha(p1)],eligible_list_corrections=stale),
        effective_unread_before_reads=len(available),
        effective_unread_after_reads=len(available)-len(complete),
        unread_categories=[[list(k),v] for k,v in sorted(Counter((a['type'],a['mode']) for a in available).items())],
        execution=groups,new_scoped_zeros=len(complete),no_natural84_result=True,
        direct_weyl_next=dict(**r['weyl_41000_direct'],top_chart_ref=sha(fp),top_chart_inverse_checked=True,
            weighted_upper_rows=l.tolist(),known_top_lower_functionals=d.tolist(),
            remaining_uncached_pivot=tops[miss[0]],actual_new_upper_reads=0,
            rule='For raw upper t_j, alpha_j=lambda[0] t_j and beta_j=lambda[1] t_j; the uncached old-pivot coefficient cancels in alpha_2 C_1-alpha_1 C_2. If both alpha reduce to zero use either. Distinct from the full-quadric channel.'))
    print(json.dumps(out,sort_keys=True,indent=2))


if __name__=='__main__':
    main()
