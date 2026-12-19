#!/usr/bin/env python3
"""Arithmetic replay of the support-selected four-row quotient; no contractions."""
from argparse import ArgumentParser
from pathlib import Path
import json

import numpy as np

from p05_full32_metric_d9_fold_72_75 import A,J,N,P,Q,load_fixed,Y,ROWS,LEDGER,CARRY


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('ledger',type=Path)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    s=A.load(a.ledger)
    b,l,c,ca=load_fixed()
    assert s['base_ledger']==LEDGER and s['natural_carry']==CARRY
    assert s['retained_literal_cells']==b['panels'][0]['literal_cells']==412
    G=np.asarray(c['carried_basis']['corrected_kernel_square'],dtype=np.int64)
    assert J.determinant(G,P)*8949%P==ca['unit']==61020
    K=np.asarray(l['corrected_old_kernel_offblock'],dtype=np.int64)
    W=np.asarray(s['reduced_functionals'],dtype=np.int64)
    assert np.array_equal(W,np.column_stack((-(K@Q.T.inverse(G)%P),np.eye(4,dtype=np.int64)))%P)
    assert not (W@np.vstack((G,K))%P).any()
    use=np.flatnonzero(np.any(W,axis=0))
    assert (use+42).tolist()==s['literal_support']
    raw={tuple(k):v for k,v in l['raw_cache']}
    prior={tuple(z['id']) for z in l['attempts'] if 'projected' in z}
    blocked={tuple(z['id']) for z in l['attempts'] if 'blocker' in z}
    archived=set(map(tuple,l['old_kernel_pivots']))
    ids,ip,Tc,_=N.top_system()
    top=[ids[i] for i in ip]
    where={k:i for i,k in enumerate(ids)}
    assert blocked==set(map(tuple,s['parked_unchanged']))
    ps=[tuple(k) for k in s['planned_ids']]
    assert len(ps)==len(set(ps)) and not set(ps)&(prior | blocked | archived | set(top))
    supports={(q['type'],q['highest'],q['mode']):q for q in s['profiles'] if 'eligible_rows' in q}
    for k in ps:
        q=supports[(*k[:2],k[-1] if len(k)==5 else 'direct')]
        assert list(k) in q['genuine_ids_ready'] and q['eligible_rows']
    def fold(k):
        return (W[:,use]@np.asarray([raw[tuple(k)][i] for i in use],dtype=np.int64)%P).tolist()
    def checked_column(r):
        k=tuple(r['id'])
        tau=Tc[:,where[k]] if len(k)<5 else np.zeros(42,dtype=np.int64)
        c=r['top_correction']
        assert [(tuple(z['id']),z['coefficient']) for z in c]==[(top[j],tau[j]) for j in np.flatnonzero(tau)]
        q=np.asarray(r['raw_folded'],dtype=np.int64)
        for z in c:
            assert z['folded']==fold(z['id'])
            q=(q-z['coefficient']*np.asarray(z['folded'],dtype=np.int64))%P
        assert len(q)==4
        proof=r['proof']
        assert len(proof['dual'])==4 and proof['combined_band_moves']<=Q.CAP
        assert all(t['peak']<=2_000_000 for t in proof['dual'])
        if proof['restored'] is not None:
            v=proof['restored']
            den=v.get('orthogonal_norm',v.get('raw_norm',v.get('norm')))
            assert pow(den,-1,P)==proof['right_norm_inverse']
        return q
    z=s['cached_control']
    assert fold(z['id'])==z['raw_folded']==[0,0,45910,0]
    assert z['norm_inverse']==z['proof']['right_norm_inverse']==22560
    assert z['corrected']==checked_column(z).tolist()==[0]*4
    H=[]
    selected=[]
    done=[]
    failures=[]
    for j,r in enumerate(s['attempts']):
        k=tuple(r['id'])
        assert k==ps[j]
        if 'blocker' in r:
            failures.append(r)
            continue
        q=checked_column(r)
        assert q.tolist()==r['projected']
        t=np.asarray([*H,q.tolist()],dtype=np.int64).T
        grows=Q.B.minor(t)['rank']>len(H)
        assert grows==r['gain']
        done.append(k)
        if grows:
            H.append(q.tolist())
            selected.append(k)
    M=np.asarray(H,dtype=np.int64).reshape(-1,4).T
    assert M.tolist()==s['projected_pivot_cols'] and list(map(list,selected))==s['selected_ids']
    r=len(H)
    ar=Q.B.minor(np.column_stack((M,Y)))['rank']
    assert r==s['projected_rank_lower'] and ar==s['target_augmented_mod_prime']
    out=dict(schema='p05-d9-support-guided-folded-72-75-audit-v1',ledger=N.W.digest(a.ledger),
             parent=LEDGER,carry=CARRY,natural_rows_certified=72,old_unit=61020,rows=list(ROWS),
             residual=Y.tolist(),prime=P,cached_raw_control=z['raw_folded'],cached_norm_inverse=22560,
             completed_ids=done,failed_reads=failures,prior_47_not_recomputed=True,
             unchanged_caps_parked=sorted(blocked),quotient_rank_lower=r,modular_augmented_rank=ar,
             selected_ids=selected,pivot_columns=M.tolist(),
             no_characteristic_zero_rank_ceiling=True,no_exact_global_annihilator_claimed=True,
             seconds=s['seconds'],rss_bytes=s['rss_bytes'])
    if r:
        chosen=np.asarray(s['subset'],dtype=np.int64)-72
        assert len(chosen)==r
        mm=M[chosen]
        residue=(Y-M@np.asarray(s['subset_modular_coefficients'],dtype=np.int64))%P
        assert residue.tolist()==s['residual_after_subset'] and not residue[chosen].any()
        joint=61020*J.determinant(mm,P)%P
        assert joint==s['subset_unit'] and joint
        out.update(rows_with_common_exact_fit=[*range(72),*s['subset']],subset_unit=joint,
                   residual_after_subset=residue.tolist(),joint_76=r==4)
        if r==4:
            assert joint==s['joint_unit']
    a.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
