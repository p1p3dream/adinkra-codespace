#!/usr/bin/env python3
"""Verify the weighted Schur ledger and extract its scoped augmented unit."""
from argparse import ArgumentParser
from pathlib import Path
import json

import numpy as np

from p05_full32_metric_d9_schur_continuation import A, B, J, N, Q, P, SEAL, normalize_saved_gauge


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('old',type=Path)
    p.add_argument('target',type=Path)
    p.add_argument('direct',type=Path)
    p.add_argument('gauge',type=Path)
    p.add_argument('work',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--old-orbit',type=Path,required=True)
    p.add_argument('--old-gauge',type=Path,required=True)
    u=p.parse_args()
    assert N.W.digest(u.old)==SEAL
    old,target,d0,g0,w=map(A.load,(u.old,u.target,u.direct,u.gauge,u.work))
    for f,k in ((u.target,'target'),(u.direct,'direct'),(u.gauge,'gauge')):
        assert N.W.digest(f)==old[k+'_sha256']
    assert w['prior']==SEAL and old['unit']==11281
    assert d0['rows']==g0['rows']==w['rows']==list(range(42,56))
    assert w['old_top_ids']==old['old_top_pivots']
    assert w['old_gauge_ids']==old['old_gauge_pivots']
    assert w['retained_exact_target_sha256']==N.W.digest(u.target)
    y=np.array([k['raw_source_mod_prime'] for k in target['targets']],dtype=np.int64)
    T=np.asarray(A.load(Q.DOC/'p05_full32_metric_b8_curvature_pilot-20261203.json')
                 ['genuine_chart_square_in_natural_row_order'],dtype=np.int64)
    v=np.array(w['old_top_coefficients'],dtype=np.int64)
    assert J.determinant(T,P)==8949
    assert np.array_equal(T@v%P,y[:42])
    ds={tuple(r['id']):np.array(r['values'],dtype=np.int64) for r in d0['reads'] if 'values' in r}
    ids=list(map(tuple,w['old_top_ids']))
    gs={tuple(r['id']):np.array(r['values'],dtype=np.int64) for r in g0['reads'] if 'values' in r}
    z=sum(v[i]*ds[k] for i,k in enumerate(ids) if k in ds)%P
    assert z.tolist()==w['imported_prefix_weighted']
    assert all(i in w['missing_modular_indices'] for i,k in enumerate(ids) if v[i] and k not in ds)
    c=w['independent_literal_sum']
    assert [int(ds[tuple(k)][c['row']-42]) for k in c['ids']]==c['literal_values']
    assert sum(x*y for x,y in zip(c['coefficients'],c['literal_values'],strict=True))%P==c['combined_value']==36458
    ok=[]
    costs=[]
    for g in w['groups']:
        items=g['items']
        factors=g['factors']
        assert [a['factor'] for a in factors]==list(range(g['factor_rank']))
        L=np.asarray([a['A'] for a in factors],dtype=np.int64).T
        R=np.asarray([a['B'] for a in factors],dtype=np.int64)
        U=np.zeros((L.shape[0],R.shape[1]),dtype=np.int64)
        for i,k,s in items:
            assert tuple(k)==ids[i] and v[i]==s and i not in ok
            assert (g['type'],g['highest'])==tuple(k[:2])
            U[k[2],k[3]]=s
            ok.append(i)
        assert np.array_equal(L@R%P,U)
        z=(z+sum(np.array(a['value'],dtype=np.int64) for a in factors))%P
        m=sum(a['moves'] for a in factors)
        assert m<=Q.CAP
        costs.append(m)
    assert ok==w['resolved_modular_indices']==old['pending_top_residue_indices']
    assert z.tolist()==w['weighted_prefix_and_missing_sum']
    q=w['gauge_shared_read']
    assert q['moves']==q['left']['moves']+sum(j['moves'] for j in q['right'])<=Q.CAP
    witness=q['archive_raw_values']
    raw=normalize_saved_gauge(q)
    assert raw.tolist()==witness
    for k,x in zip(q['ids'],raw,strict=True):
        assert tuple(k) not in gs
        gs[tuple(k)]=np.array(x,dtype=np.int64)
    G=np.array([gs[i] for i in B.GAUGES],dtype=np.int64).T
    assert J.determinant(G[:10],P)*8949%P==50998
    words,final,projections=N.row_system(u.old_orbit,u.old_gauge)
    assert list(map(list,words))==w['word_labels'][:10]
    orbit=A.load(u.old_orbit)
    Y=np.array(orbit['baseline_row_coefficients'],dtype=np.int64)
    assert np.array_equal((G[6:8,6:8]-Y@G[:6,6:8])%P,projections['older_schur'])
    pair=np.array(projections['new_eight_corrected_pair'],dtype=np.int64)
    assert (pair@G[:10,8]%P).tolist()==projections['last_gain']
    assert int(final@G[:10,9]%P)==42653
    r0=(y[42:56]-z)%P
    assert r0.tolist()==w['after_top_lift']
    c=np.array(w['gauge_coefficients'],dtype=np.int64)
    r52=(r0-G@c)%P
    assert r52.tolist()==w['residual_after_52'] and not r52[:10].any()
    x=gs[('scalar','22111',0,0,'radical')]
    M=np.column_stack((G,x))
    pivot=[*range(10),12]
    assert J.determinant(M[pivot],P)*8949%P==11281
    w11=np.array(w['gauge_coefficients_unreduced_11'],dtype=np.int64)
    r53=(r0-M@w11)%P
    assert r53.tolist()==w['residual_after_53'] and not r53[pivot].any()
    d=[]
    for i in (10,11,13):
        # Append the actual target column and use its top-lift subtraction
        # to read the determinant on this selected 54-row square.
        u0=J.determinant(np.column_stack((M,r0))[[*pivot,i]],P)*8949%P
        assert u0==11281*int(r53[i])%P
        d.append(dict(row=42+i,residue=int(r53[i]),augmented_unit=int(u0),
                      exact_exclusion_selected_53_span=bool(u0)))
    out=dict(schema='p05-schur-56-row-ledger-audit-v1',parent=SEAL,work=N.W.digest(u.work),
             exact_target_sha256=N.W.digest(u.target),block=list(range(56)),genuine_pivot_count=53,
             checked_weighted_ids=len(ok),bilinear_factors=sum(g['factor_rank'] for g in w['groups']),
             direct_groups=len(costs),max_direct_group_moves=max(costs),total_direct_moves=sum(costs),
             gauge_moves=q['moves'],gauge_raw_packets=q['prior_packets'],gauge_folded_packets=q['folded_packets'],
             archived_schur_stages_reproduced=[projections['older_schur'],projections['last_gain'],42653],
             residual_after_52=r52[10:].tolist(),residual_after_53=r53[10:].tolist(),
             row_units_after_53=d,full_chart_membership_decided=False)
    u.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
