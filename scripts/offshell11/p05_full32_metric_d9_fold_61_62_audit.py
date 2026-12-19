#!/usr/bin/env python3
"""Replay the retained two-row values and scoped determinant certificates."""
from argparse import ArgumentParser
from pathlib import Path
import json

import numpy as np

from p05_full32_metric_d9_fold_61_62 import A, J, N, P, Q, SEAL, PANEL, TARGET, Y, PROW


def main():
    p=ArgumentParser(description=__doc__)
    for k in ('carry','panel','target','ledger','out'):
        p.add_argument(k,type=Path)
    u=p.parse_args()
    assert all(N.W.digest(f)==s for f,s in ((u.carry,SEAL),(u.panel,PANEL),(u.target,TARGET)))
    carry,pa,src,w=map(A.load,(u.carry,u.panel,u.target,u.ledger))
    c=carry['panels'][-1]
    assert w['parent']==SEAL and w['parent_panel']==PANEL and w['target_sha256']==TARGET
    assert w['projected_rows']==PROW and w['literal_rows']==list(range(42,64))
    assert w['word_labels']==[v['coordinate']['word'] for v in src['targets'][42:64]]
    assert w['kept_rows']==c['subset_row_ids']==[*range(61),63]
    U=np.asarray(pa['old_row_elimination'],dtype=np.int64)
    W=np.column_stack((-U[[1,2]],np.eye(4,dtype=np.int64)[[1,2]]))%P
    assert W.tolist()==w['literal_functionals']
    assert c['residual_after_subset_lift'][1:3]==Y.tolist()==w['target']
    assert (Y[1]-21052*Y[0])%P==0
    assert c['scoped_augmented_units']==[[61,27114],[62,50497]]
    ids,ip,Tc,sha=N.top_system()
    tau=lambda k:Tc[:,ids.index(k)] if len(k)<5 else np.zeros(42,dtype=np.int64)
    top=[ids[i] for i in ip]
    assert sha==w['archived_top_sha256']
    raw={tuple(k):v for k,v in pa['raw_cache']}
    support=np.flatnonzero(np.any(W,axis=0))
    def raw_col(k):
        return np.asarray(raw[k],dtype=np.int64)
    def F(k):
        return W[:,support]@np.array([raw[k][j] for j in support],dtype=np.int64)%P
    def column(k):
        v=raw_col(k)
        for i in np.flatnonzero(tau(k)):
            v=(v-int(tau(k)[i])*raw_col(top[i]))%P
        return v
    old_k=list(map(tuple,c['subset_kernel_pivots']))
    G=np.asarray([column(k) for k in old_k],dtype=np.int64).T
    p0=np.array(c['subset_row_ids'][42:])-42
    assert G[p0].tolist()==c['subset_corrected_kernel_square']
    assert J.determinant(G[p0],P)*8949%P==36376==w['old_unit']
    assert not (W@G%P).any()
    seen=set()
    for rec in pa['attempts']:
        if 'projected' in rec:
            key=tuple(rec['id'])
            assert column(key).shape==(22,)
            assert (W@column(key)%P).tolist()==rec['projected'][1:3]
            seen.add(key)
    assert len(seen)==w['cached_check_count']
    seen.update(old_k)
    fit={}
    H=np.zeros((2,0),dtype=np.int64)
    piv=[]
    blockers=[]
    parallel=[]
    complete=0
    def proof(z,key,value):
        v=np.asarray(value,dtype=np.int64)
        if not z:
            assert np.array_equal(v,F(key))
            return
        assert z['folded_before_exterior'] and z['combined_band_moves']<=Q.CAP
        assert z['left']['peak']<=2_000_000
        m=z['right_copy']
        if m and m['copy']=='raw via cached orthogonal compensation':
            T=np.asarray(z['highest_normalization']['copy_normalization']['change_matrix'],dtype=np.int64)
            N0=np.asarray(z['highest_normalization']['copy_normalization']['original_highest_copy_gram'],dtype=np.int64)
            j=key[3]
            a=np.array([F((*key[:3],i,key[4])) for i in range(j)],dtype=np.int64)
            assert a.tolist()==m['lower_raw']
            assert T[j].tolist()==m['orthogonal_from_raw'] and int(N0[j,j])==m['raw_norm']
            u=(m['orthogonal_norm']*np.asarray(m['orthogonal_values'],dtype=np.int64) -
               T[j,:j]@(np.diag(N0)[:j,None]*a%P))*pow(m['raw_norm'],-1,P)%P
            assert np.array_equal(u,v)
    for z in w['attempts']:
        k=tuple(z['id'])
        assert k not in seen
        seen.add(k)
        if 'blocker' in z:
            blockers.append(dict(id=k,problem=z['blocker']))
            continue
        complete+=1
        v=np.array(z['raw_functionals'],dtype=np.int64)
        proof(z['literal_read'],k,v)
        t=tau(k)
        assert [tuple(r['id']) for r in z['top_support']]==[top[j] for j in np.flatnonzero(t)]
        for r,j in zip(z['top_support'],np.flatnonzero(t),strict=True):
            assert r['coefficient']==int(t[j])
            proof(r['read'],tuple(r['id']),r['values'])
            v=(v-int(t[j])*np.asarray(r['values'],dtype=np.int64))%P
        assert v.tolist()==z['projected']
        transverse=int(v[1]-21052*v[0])%P
        assert transverse==z['transverse']
        if not transverse and v.any():
            parallel.append(k)
        M=np.column_stack((H,v))
        if Q.B.minor(M)['rank']>H.shape[1]:
            piv.append(k)
            H=M
        fit[k]=v.tolist()
    assert list(map(list,piv))==w['pivots'] and H.tolist()==w['pivot_columns']
    rank=len(piv)
    aug=Q.B.minor(np.column_stack((H,Y)))['rank']
    assert rank==w['tested_quotient_rank'] and aug==w['target_augmented_rank']
    unit=None
    witness=None
    extra=None
    if rank==2:
        unit=J.determinant(H,P)*36376%P
        assert unit==w['combined_unit'] and unit
        witness=w['correction_weights_mod_prime']
        assert np.array_equal(H@witness%P,Y)
    elif rank==1 and aug==2:
        extra=J.determinant(np.column_stack((H,Y)),P)*36376%P
        assert extra
    out=dict(schema='p05-d9-folded-61-62-audit-v1',parent=SEAL,ledger=N.W.digest(u.ledger),
             target=Y.tolist(),rows=PROW,literal_functionals=W.tolist(),old_unit=36376,
             completed_candidates=complete,blocked=blockers,quotient_rank_lower=rank,
             target_augmented_residue_rank=aug,parallel_nonzero_candidates=parallel,
             projected_pivots=[dict(id=k,values=fit[k]) for k in piv],
             common_64_unit=unit,candidate_weights_mod_prime=witness,selected_span_obstruction_unit=extra,
             exact_membership_64_certified=bool(unit),full_104_membership_decided=False,
             seconds=w['seconds'],peak_rss_bytes=w['rss_bytes'])
    u.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
