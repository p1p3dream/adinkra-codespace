#!/usr/bin/env python3
"""Replay the projection, pivot selection and unit on the fixed 56-row block."""
from argparse import ArgumentParser
from pathlib import Path
import hashlib
import json

import numpy as np

from p05_full32_metric_d9_quotient_56 import (
    A, CH, J, N, P, Q, QR, QT, ROWS, UIP, WORK, lift_projector, saved_cols,
)


def main():
    p=ArgumentParser(description=__doc__)
    for k in ('parent','audit','direct','gauge','work','out'):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    assert N.W.digest(a.parent)==CH and N.W.digest(a.audit)==WORK
    s,t,d,g,w=map(A.load,(a.parent,a.audit,a.direct,a.gauge,a.work))
    g0,old,G,L=lift_projector(s,saved_cols(g))
    assert L.tolist()==w['quotient_matrix'] and G.tolist()==w['old_gauge_raw_values']
    assert list(map(list,old))==w['old_gauge_pivots']
    assert w['parent']==CH and w['prior_audit']==WORK
    assert w['word_labels']==s['word_labels'] and w['quotient_rows']==ROWS
    v=np.asarray(t['residual_after_53'],dtype=np.int64)[[0,1,3]]
    assert (L@s['after_top_lift']%P).tolist()==v.tolist()==w['target']
    ids,ip,C,sha=N.top_system()
    assert [list(ids[i]) for i in ip]==w['old_top_pivots']
    dc={tuple(c['id']):np.asarray(c['values'],dtype=np.int64) for c in w['raw_direct_cache']}
    for k,col in saved_cols(d).items():
        assert np.array_equal(dc[k],col)
    H=np.zeros((3,0),dtype=np.int64)
    tested=set()
    piv=[]
    blocked=[]
    completed=0
    costs=[]
    pivot_details=[]
    def count(p0):
        c=p0['right_moves']+p0['exterior_moves']
        assert 0<=c<=p0['total_block_moves']<=Q.CAP
        assert max(p0['right_peak'],p0['left_peak'])<=2_000_000
        costs.append(c)
    for c in w['attempts']:
        key=tuple(c['id'])
        assert key not in tested
        tested.add(key)
        if 'blocker' in c:
            assert 'projected' not in c
            blocked.append(dict(id=key,blocker=c['blocker']))
            continue
        completed+=1
        raw=np.asarray(c['values'],dtype=np.int64)
        if c['kind']=='cached gauge':
            assert key not in old and np.array_equal(raw,g0[key])
        elif c['kind']=='new gauge':
            p0=c['literal_read']
            count(p0)
            if key[0]=='symmetric_traceless':
                D=np.asarray(p0['normalization']['copy_normalization']['change_matrix'],dtype=np.int64)
                j=key[3]
                assert Q.T.inverse(D)[j].tolist()==p0['raw']['orthogonal_to_raw']
                H0=p0['normalization']['copy_normalization']['original_highest_copy_gram']
                assert p0['raw']['original_norm']==H0[j][j] and H0[j][j]
        else:
            assert c['kind']=='direct nonpivot' and np.array_equal(raw,dc[key])
            n=c['archived_top_id']
            assert ids[n]==key and n not in ip
            p0=c['literal_read']
            if p0:count(p0)
            for cc in c['fresh_old_pivot_reads']:
                assert np.array_equal(dc[tuple(cc['id'])],cc['values'])
                count(cc['read'])
            tau=C[:,n]
            assert np.array_equal(tau,c['old_top_coefficients_mod_prime'])
            corr=np.zeros(14,dtype=np.int64)
            for i in np.flatnonzero(tau):
                corr=(corr+int(tau[i])*dc[ids[ip[i]]])%P
            raw=(raw-corr)%P
            assert raw.tolist()==c['top_subtracted_values']
        z=L@raw%P
        assert z.tolist()==c['projected']
        M=np.column_stack((H,z))
        if Q.B.minor(M)['rank']>H.shape[1]:
            piv.append(key)
            H=M
            pivot_details.append(dict(id=key,full_quotient=z.tolist(),raw_14=c['values'],
                         old_top_ids=c.get('nonzero_top_ids',[]),
                         normalizations=c.get('literal_read',{})))
    assert list(map(list,piv))==w['pivot_ids'] and H.tolist()==w['pivot_columns']
    r=len(piv)
    minor=Q.B.minor(H) if r else dict(rank=0,rows=[],cols=[],determinant=1)
    assert minor['rank']==r==w['rank']
    h=sorted(minor['rows'])
    M=np.column_stack((H,v))
    a_rank=Q.B.minor(M)['rank']
    assert a_rank==w['target_augmented_residue_rank']
    assert minor['cols']==list(range(r))
    a_unit=[]
    for j in range(3):
        if j not in h:
            dt=J.determinant(M[[*h,j]],P)*UIP%P
            a_unit.append(dict(row=ROWS[j],unit=dt))
    unit=J.determinant(H[h],P)*UIP%P if r else UIP
    continuation=None
    if r==3:
        assert unit==w['combined_56_unit']
        x=np.asarray(w['correction_coefficients_mod_prime'],dtype=np.int64)
        assert np.array_equal(H@x%P,v)
        b0=np.asarray(s['old_top_coefficients'],dtype=np.int64)
        tb=np.zeros_like(b0)
        after_top=np.asarray(s['after_top_lift'],dtype=np.int64)
        corrected=after_top.copy()
        for pivot_id,coef in zip(piv,x,strict=True):
            rec=next(c for c in w['attempts'] if tuple(c['id'])==pivot_id)
            if rec['kind']=='direct nonpivot':
                tb=(tb+int(coef)*np.asarray(rec['old_top_coefficients_mod_prime'],dtype=np.int64))%P
                col=rec['top_subtracted_values']
            else:
                col=rec['values']
            corrected=(corrected-int(coef)*np.asarray(col,dtype=np.int64))%P
        b=(b0-tb)%P
        c=Q.T.inverse(G[QR])@corrected[QR]%P
        assert not ((corrected-G@c)%P).any()
        continuation=dict(raw_top_ids=w['old_top_pivots'],raw_top_coefficients=b.tolist(),
                          raw_gauge_ids=old,raw_gauge_coefficients=c.tolist(),
                          appended_ids=piv,appended_coefficients=x.tolist(),
                          exact_basis='literal normalized columns; solve M_56^-1 y_56 over Q(i)',
                          exact_coefficients_not_inferred_from_residues=True)
    out=dict(schema='p05-56-three-direction-quotient-audit-v1',ledger=N.W.digest(a.work),
             parent=CH,archived_top_sha256=sha,rows=ROWS,raw_b=G.tolist(),
             checked_candidate_columns=completed,blocked=blocked,
             tested_quotient_rank_mod_prime=r,selected_pivots=pivot_details,
             selected_chart_rows=[*range(52),54,*[ROWS[i] for i in h]],
             selected_genuine_rank_lower=53+r,selected_unit=unit,
             augmented_scope_units=a_unit,augmented_residue_rank=a_rank,
             exact_exclusion_selected_span=any(c['unit'] for c in a_unit),
             exact_common_lift_all_56=(r==3),full_104_membership_decided=False,
             continuation_coefficients_mod_prime=continuation,
             counted_new_moves=sum(costs),ledger_last_stage_seconds=w['seconds'],
             ledger_last_stage_rss_bytes=w['rss_bytes'],cached_raw_direct_columns=len(dc))
    a.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
