#!/usr/bin/env python3
"""Replay rank gains from only new folded top-kernel columns."""
from argparse import ArgumentParser
from pathlib import Path
import json

import numpy as np

from p05_full32_metric_d9_disjoint_panels import A,J,N,P,Q,TARGET


def main():
    p=ArgumentParser(description=__doc__)
    for k in ('panel','panel_audit','fresh','out'):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    x,u,v=map(A.load,(a.panel,a.panel_audit,a.fresh))
    assert u['panels'][-1]['ledger']==v['parent']==N.W.digest(a.panel)
    assert v['target_sha256']==x['target_sha256']==TARGET
    assert [x['start'],x['stop']]==[64,68] and v['scope_rows']==list(range(64,68))
    assert v['old_unit']==x['old_unit']==55197
    W=np.column_stack((-np.asarray(x['old_row_elimination'],dtype=np.int64),np.eye(4,dtype=np.int64)))%P
    assert W.tolist()==v['literal_functionals']
    ys=np.asarray(x['residual_after_old_witness'],dtype=np.int64)
    assert ys.tolist()==v['residual']==u['panels'][-1]['residual']
    hav={tuple(r['id']) for r in x['attempts']}|set(map(tuple,x['old_kernel_pivots']))
    g=[r for r in x['attempts'] if r.get('gains_minor')]
    assert len(g)==v['old_rank_gain']
    assert [dict(id=r['id'],projected=r['projected']) for r in g]==v['old_projected_pivots']
    raw={tuple(k):val for k,val in x['raw_cache']}
    use=np.flatnonzero(np.any(W,axis=0))
    cache={}
    def F(key):
        if key in cache:
            return cache[key]
        return W[:,use]@np.asarray([raw[key][j] for j in use],dtype=np.int64)%P
    n=0
    blocks=[]
    for z in v['attempts']:
        key=tuple(z['id'])
        assert key not in hav
        hav.add(key)
        assert key[4] in ('full','radical')
        if 'blocker' in z:
            blocks.append(dict(id=key,problem=z['blocker']))
            continue
        n+=1
        a0=np.asarray(z['projected'],dtype=np.int64)
        c=z['literal_read']
        assert c['folded_before_exterior'] and c['combined_band_moves']<=Q.CAP
        w=c['right_copy']
        if w and w['copy']=='raw via cached orthogonal compensation':
            M=np.asarray(c['highest_normalization']['copy_normalization']['change_matrix'],dtype=np.int64)
            N0=np.asarray(c['highest_normalization']['copy_normalization']['original_highest_copy_gram'],dtype=np.int64)
            j=key[3]
            old=np.asarray([F((*key[:3],i,key[4])) for i in range(j)],dtype=np.int64)
            assert old.tolist()==w['lower_raw']
            z0=(w['orthogonal_norm']*np.asarray(w['orthogonal_values'],dtype=np.int64)
                - M[j,:j]@(np.diag(N0)[:j,None]*old%P))*pow(w['raw_norm'],-1,P)%P
            assert np.array_equal(z0,a0)
        cache[key]=a0
        m=np.asarray([r['projected'] for r in g]+[z['projected']],dtype=np.int64).T
        gain=Q.B.minor(m)['rank']>len(g)
        assert gain==bool(z.get('gains_minor'))
        if gain:g.append(z)
    H=np.asarray([r['projected'] for r in g],dtype=np.int64).T
    assert H.tolist()==v['pivot_columns']
    rank=len(g)
    arank=Q.B.minor(np.column_stack((H,ys)))['rank']
    assert rank==v['tested_quotient_rank'] and arank==v['target_augmented_rank']
    r=sorted(Q.B.minor(H)['rows'])
    u0=55197*J.determinant(H[r],P)%P
    zz=Q.T.inverse(H[r])@ys[r]%P
    rest=(ys-H@zz)%P
    assert not rest[r].any()
    extra=[(64+i,u0*int(rest[i])%P) for i in range(4) if i not in r]
    if rank==4:
        assert v['combined_unit']==u0 and v['correction_coefficients_mod_prime']==zz.tolist()
    else:
        assert [64+i for i in r]==v['certified_subset']
        assert u0==v['certified_subset_unit'] and [list(w) for w in extra]==v['augmented_scope_units']
    out=dict(schema='p05-panel64-fresh-folded-audit-v1',literal_panel=N.W.digest(a.panel),
             literal_panel_audit=N.W.digest(a.panel_audit),folded_ledger=N.W.digest(a.fresh),
             target_sha256=TARGET,scope_rows=list(range(64,68)),residual=ys.tolist(),
             certified_row_ids=[*range(64),*[64+i for i in r]],common_unit=u0,
             selected_rank_lower=64+rank,selected_span_augmented_units=extra,
             residual_after_selected_lift=rest.tolist(),correction_weights_mod_prime=zz.tolist(),
             whole_panel_covered=rank==4,candidates=[dict(id=z['id'],read=z['projected']) for z in g],
             completed_fresh_reads=n,blocked_fresh_reads=blocks,
             seconds=v['seconds'],peak_rss_bytes=v['rss_bytes'])
    a.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
