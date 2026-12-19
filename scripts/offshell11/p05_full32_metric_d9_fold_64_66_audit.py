#!/usr/bin/env python3
"""Replay the signed two-coordinate duals and the 68-row exact unit."""
from argparse import ArgumentParser
from pathlib import Path
import json

import numpy as np

from p05_full32_metric_d9_fold_64_66 import A,J,N,P,Q,SEAL,FOLDED,LITERAL,TARGET,Y,ROWS,SLOPE


def main():
    p=ArgumentParser(description=__doc__)
    for k in ('audit66','fold66','literal66','target','ledger','out'):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    assert all(N.W.digest(f)==s for f,s in ((a.audit66,SEAL),(a.fold66,FOLDED),(a.literal66,LITERAL),(a.target,TARGET)))
    o,f,l,s=map(A.load,(a.audit66,a.fold66,a.literal66,a.ledger))
    assert s['parent']==SEAL and s['folded66']==FOLDED and s['literal66']==LITERAL
    assert s['rows']==list(ROWS) and s['residual']==Y.tolist() and s['old_unit']==48503
    W=np.asarray(s['literal_functionals'],dtype=np.int64)
    assert np.array_equal(W,np.asarray(f['literal_functionals'],dtype=np.int64)[[0,2]])
    A0=np.column_stack((-np.asarray(l['old_row_elimination'],dtype=np.int64),np.eye(4,dtype=np.int64)))%P
    assert np.array_equal(W,A0[[0,2]])
    use=np.flatnonzero(np.any(W,axis=0))
    assert (use+42).tolist()==s['used_literals']
    assert o['residual_after_selected_lift'][::2]==Y.tolist()
    assert all(r['read'][::2]==[0,0] for r in o['candidates'])
    raw={tuple(k):v for k,v in l['raw_cache']}
    imports={tuple(t['id']):t['projected'][::2] for t in f['attempts'] if 'projected' in t}
    def cached(k):
        if k in imports:
            return imports[k]
        return (W[:,use]@np.asarray([raw[k][j] for j in use],dtype=np.int64)%P).tolist()
    ids,ip,T,_=N.top_system()
    top=[ids[j] for j in ip]
    tau=lambda k:T[:,ids.index(k)] if len(k)<5 else np.zeros(42,dtype=np.int64)
    tests=set()
    for r in l['attempts']:
        if 'projected' not in r:continue
        k=tuple(r['id'])
        v=np.asarray(cached(k),dtype=np.int64)
        for j in np.flatnonzero(tau(k)):
            v=(v-int(tau(k)[j])*np.asarray(cached(top[j]),dtype=np.int64))%P
        assert v.tolist()==r['projected'][::2]
        tests.add(k)
    tests.update(imports)
    assert len(tests)==s['old_candidates_verified']==56
    H=np.zeros((2,0),dtype=np.int64)
    keys=[]
    blockers=[]
    costs=[]
    def proof(k,v,q):
        if q is None:
            assert v==cached(k)
            return
        assert q['combined_band_moves']<=Q.CAP and max(j['peak'] for j in q['dual'])<=2_000_000
        costs.append(q['right_moves']+sum(a['moves'] for a in q['dual']))
        restore=q['restored']
        i,j=q['normalized_pair']
        if restore and restore['basis']=='orthogonal with raw compensation':
            n=q['normalization']['copy_normalization']
            T=np.asarray(n['change_matrix'],dtype=np.int64)
            rn=np.diag(np.asarray(n['original_highest_copy_gram'],dtype=np.int64))
            ls=[i,*q['control_left']]
            assert [k[2],k[3]]==[i,j] and rn[j]==restore['raw_norm']
            norm=n['unit_pivots'][j]
            assert norm==restore['orthogonal_norm'] and pow(norm,-1,P)==q['right_norm_inverse']
            old=np.asarray([[cached((*k[:2],ell,kk,k[4])) for kk in range(j)] for ell in ls],dtype=np.int64)
            assert old.tolist()==restore['lower_raw_values'] and T[j].tolist()==restore['orthogonal_from_raw']
            R=np.asarray(restore['orthogonal_values'],dtype=np.int64)
            for row,M in enumerate(old):
                V=(norm*R[row]-T[j,:j]@(rn[:j,None]*M%P))*pow(int(rn[j]),-1,P)%P
                if not row:
                    assert V.tolist()==v
                else:
                    assert V.tolist()==q['cached_control']==cached((*k[:2],ls[row],j,k[4]))
        elif restore and restore['basis']=='raw':
            assert pow(restore['raw_norm'],-1,P)==q['right_norm_inverse']
    for r in s['attempts']:
        k=tuple(r['id'])
        assert k not in tests
        tests.add(k)
        if 'blocker' in r:
            blockers.append(dict(id=k,detail=r['blocker']))
            continue
        v=np.asarray(r['raw_folded'],dtype=np.int64)
        proof(k,v.tolist(),r['proof'])
        need=np.flatnonzero(tau(k))
        assert [tuple(t['id']) for t in r['top_support']]==[top[i] for i in need]
        for z,i in zip(r['top_support'],need,strict=True):
            assert z['coefficient']==int(tau(k)[i])
            proof(top[i],z['folded'],z['proof'])
            v=(v-int(tau(k)[i])*np.asarray(z['folded'],dtype=np.int64))%P
        assert v.tolist()==r['projected'] and int(v[1]-SLOPE*v[0])%P==r['transverse']
        B0=np.column_stack((H,v))
        if Q.B.minor(B0)['rank']>len(keys):
            H=B0
            keys.append(k)
        if len(k)==5:
            imports[k]=r['raw_folded']
    assert H.tolist()==s['pivot_columns'] and list(map(list,keys))==s['pivot_ids']
    r=len(keys)
    assert r==s['quotient_rank']
    good=s.get('common_68_by_unit',False)
    out=dict(schema='p05-folded-64-66-common-unit-audit-v1',parent=SEAL,folded_ledger=N.W.digest(a.ledger),
             exact_target_sha256=TARGET,opened_rows=ROWS,selected_pivot_ids=keys,
             two_row_residual=Y.tolist(),row_functionals=W.tolist(),
             projected_pivot_columns=H.tolist(),quotient_rank=r,full_68_membership_certified=good,
             blocked_attempts=blockers,counted_moves=sum(costs),seconds=s['seconds'],peak_rss_bytes=s['rss_bytes'])
    if good:
        u=J.determinant(H,P)
        z=np.array(s['correction_coefficients_mod_prime'],dtype=np.int64)
        assert np.array_equal(H@z%P,Y)
        j0=u*48503%P
        assert u==s['quotient_unit'] and j0==s['joint_unit']
        natural=[*range(64),65,67,64,66]
        parity=(-1)**sum(a>b for i,a in enumerate(natural) for b in natural[i+1:])
        assert parity==-1
        out.update(joint_unit_appended_order=j0,joint_unit_natural_order=parity*j0%P,
                   natural_row_order_sign=parity,weights_mod_prime=z.tolist(),contiguous_prefix=68)
    a.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
