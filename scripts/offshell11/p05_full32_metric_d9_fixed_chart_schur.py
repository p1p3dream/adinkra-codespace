#!/usr/bin/env python3
"""Replay the imported target, partial subtraction, and the 53-row unit."""
from argparse import ArgumentParser
from pathlib import Path
import json

import numpy as np

from p05_full32_metric_d9_genuine_chart_batch import A, CHART, GAUGES, J, N, P, Q


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('target',type=Path)
    p.add_argument('gauge',type=Path)
    p.add_argument('direct',type=Path)
    p.add_argument('source_work',type=Path)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    g,d,y=[A.load(f) for f in (a.gauge,a.direct,a.target)]
    assert g['chart_sha256']==d['chart_sha256']==y['chart_sha256']==CHART
    assert g['rows']==d['rows']==list(range(42,56))
    assert g['word_labels']==d['word_labels']==[c['coordinate']['word'] for c in y['targets'][42:56]]
    assert g['gauge_pivots']==d['gauge_pivots']==list(map(list,GAUGES))
    assert g['top_pivots']==d['top_pivots'] and len(d['top_pivots'])==42
    seal=Q.DOC/'p05_full32_metric_b8_curvature_pilot-20261203.json'
    assert N.W.digest(seal)==g['top_sha256']==d['top_sha256']
    T0=np.asarray(A.load(seal)['genuine_chart_square_in_natural_row_order'],dtype=np.int64)
    assert J.determinant(T0,P)==8949
    ti=Q.T.inverse(T0)
    assert np.array_equal(ti@T0%P,np.eye(42,dtype=np.int64))
    rhs=np.asarray([r['raw_source_mod_prime'] for r in y['targets']],dtype=np.int64)
    up=ti@rhs[:42]%P
    assert np.array_equal(T0@up%P,rhs[:42])

    def cols(o):
        ds={tuple(x['id']):x['values'] for x in o['reads'] if 'values' in x}
        assert all(len(v)==14 for v in ds.values())
        return ds
    gv,dv=cols(g),cols(d)
    extra=('scalar','22111',0,0,'radical')
    G=np.asarray([gv[q] for q in (*GAUGES[:6],extra)],dtype=np.int64).T
    # Normalize by the first six old genuine gauges. The old interpolation
    # is checked on all ten rows, including the two unmeasured old pivots'
    # row directions. We need no lower-left reads of those pivot columns.
    small=G[:6,:6]
    assert J.determinant(small,P)==15196
    U=Q.T.inverse(small)@G[:6,6]%P
    b=(G[:,6]-G[:,:6]@U)%P
    assert not b[:10].any() and b[10:].tolist()==[0,0,48417,0]
    assert J.determinant(G[[0,1,2,3,4,5,12]],P)==9423
    assert 8949*15196%P==32929
    joint=50998*int(b[12])%P
    assert joint==11281
    idx=[i for i,k in enumerate(d['top_pivots']) if tuple(k) in dv]
    D0=np.asarray([dv[tuple(d['top_pivots'][i])] for i in idx],dtype=np.int64).T
    part=(rhs[42:56]-D0@up[idx])%P
    assert idx==list(range(7)) and part[12]==5587
    missing_active=[i for i in range(42) if up[i] and i not in idx]
    gm=[k for k in GAUGES if k not in gv]
    missing_exact=[i for i in range(42) if i not in idx]
    new0=a.source_work/'receipt.json'
    assert N.W.digest(new0)==y['new_25_receipt']
    nw=A.load(new0)
    moves=[]
    fresh=[]
    for rec in nw['batches']:
        f=a.source_work/rec['file']
        assert N.W.digest(f)==rec['sha256']
        b0=A.load(f)
        fresh+=b0['rows']
        for seg in b0['projection']:
            for line in seg['native_runs']:
                tag,move,live,*_=line.split()
                assert tag=='ok' and int(move)<=15_000_000 and int(live)<=2_000_000
                moves.append([int(move),int(live)])
    assert nw['rows']==fresh and len(fresh)==25
    out=dict(schema='p05-genuine-53-unit-and-104-target-v1', prime=P, chart=CHART,
             target_sha256=N.W.digest(a.target),gauge_sha256=N.W.digest(a.gauge),
             direct_sha256=N.W.digest(a.direct),old_52_sha256=CERT,old_unit=50998,
             old_top_pivots=g['top_pivots'],old_gauge_pivots=GAUGES,
             genuine_rank_lower=53,genuine_rank_exact=False,
             admitted_row=54,admitted_column=extra,minor_rows=[*range(52),54],unit=joint,
             six_gauges_plus_new=G.tolist(),old_gauge_elimination_coefficients=U.tolist(),
             appended_column_after_elimination_in_rows_42_through_55=b.tolist(),
             new_gauge_small_unit=9423,quotient_offblock_rows=g['rows'],
             offblock_target_residues=rhs[42:56].tolist(),
             old_top_inverse_mod_prime=ti.tolist(),old_top_coefficients_mod_prime=up.tolist(),
             partial_after_top_subtraction_mod_prime=part.tolist(),
             pending_top_residue_indices=missing_active,pending_exact_top_columns=missing_exact,
             pending_old_gauge_ids=gm,
             exact_factored_residual='u=T^-1 y_T; w=G_old^-1(y_old-Q_old u); z=y_new-Q_new u-G_new w',
             residual_exact_formula_scope='matrix entries denote literal evaluation of normalized pivots',
             partial_subtraction_not_full_schur=True,full_residual_numeric=False,
             full_104_membership_decided=False,
             fresh_target_cost=dict(seconds=nw['seconds'],rss_bytes=nw['max_rss_bytes'],
                source_cofactor_moves=nw['source_cofactor_work'],native_jobs=len(moves),
                native_moves=sum(x[0] for x in moves),max_native_moves=max(x[0] for x in moves),
                max_native_entries=max(x[1] for x in moves)),
             gauge_cost=dict(seconds=g['seconds'],rss_bytes=g['rss_bytes'],
                             completed_columns=len(gv),blocked_groups=len([r for r in g['reads'] if 'blocker' in r]),
                             nonadditive_cumulative_moves_by_type={
                                 '/'.join(k):max(int(q.get('combined_moves',q.get('combined_moves_completed',0)))
                                                 for q in g['reads'] if tuple(q['id'][:2])==k)
                                 for k in {tuple(q['id'][:2]) for q in g['reads']}}),
             direct_cost=dict(seconds=d['seconds'],rss_bytes=d['rss_bytes'],completed_columns=len(dv),
                              stop='41000 archived receipt lacks R_copy_normalization field; one-copy normalization resolver added but no replay'))
    a.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


CERT='73f2a820d0e680da5d86928f0cb2d85383a6456c7cf2935c370329fd905b9047'

if __name__=='__main__':
    main()
