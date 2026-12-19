#!/usr/bin/env python3
"""Replay the folded functional, normalized winning copy and exact 60-row unit."""
from argparse import ArgumentParser
from pathlib import Path
import json

import numpy as np

from p05_full32_metric_d9_row59_fold import A, D, J, N, P, Q, SEAL, PANEL, TARGET


def main():
    p=ArgumentParser(description=__doc__)
    for k in ('carry','panel','target','ledger','out'):
        p.add_argument(k,type=Path)
    u=p.parse_args()
    for path,sha in ((u.carry,SEAL),(u.panel,PANEL),(u.target,TARGET)):
        assert N.W.digest(path)==sha
    ca,pa,t,s=map(A.load,(u.carry,u.panel,u.target,u.ledger))
    assert s['parent']==SEAL and s['panel']==PANEL and s['target_sha256']==TARGET
    assert s['rows']==list(range(42,60))
    assert s['word_labels']==[z['coordinate']['word'] for z in t['targets'][42:60]]
    old=ca['panels'][-1]['compatible_prefix_carry']
    ids,ip,Tc,_=N.top_system()
    top=[ids[i] for i in ip]
    ix={k:j for j,k in enumerate(ids)}
    tau=lambda k:Tc[:,ix[k]] if len(k)<5 else np.zeros(42,dtype=np.int64)
    d=np.asarray(D,dtype=np.int64)
    assert s['four_row_functional']==list(D)
    L0=np.array(pa['old_row_elimination'],dtype=np.int64)
    W=np.r_[(-d@L0)%P,d%P]
    assert W.tolist()==s['literal_functional']
    G=np.asarray(old['corrected_kernel_square'],dtype=np.int64)
    H=np.array([r['projected'] for r in pa['attempts'] if r.get('gains_minor')],dtype=np.int64).T
    assert not (d@H%P).any()
    rhs=int(d@pa['residual_after_old_witness']%P)
    assert rhs==42783==s['residual']
    raw={tuple(k):v for k,v in old['raw_cache']}
    def F(k):
        return sum(int(w)*raw[k][j] for j,w in enumerate(W) if w)%P
    used=set()
    for z in pa['attempts']:
        if 'projected' in z:
            k=tuple(z['id'])
            f=F(k)
            tau0=tau(k)
            assert (f-sum(int(tau0[i])*F(top[i]) for i in np.flatnonzero(tau0)))%P==int(d@z['projected']%P)
            used.add(k)
    assert len(used)==s['cached_sanity']
    tested=set()
    winner=None
    complete=0
    for z in s['attempts']:
        k=tuple(z['id'])
        assert k not in tested and k not in used
        tested.add(k)
        if 'blocker' in z:continue
        complete+=1
        ts=tau(k)
        support=z['top_support']
        assert [tuple(t['id']) for t in support]==[top[i] for i in np.flatnonzero(ts)]
        tv=0
        for t0,i in zip(support,np.flatnonzero(ts),strict=True):
            assert t0['coefficient']==int(ts[i]) and t0['value']==F(top[i])
            tv=(tv+t0['coefficient']*t0['value'])%P
        p0=z['read']
        assert p0['folded_before_exterior'] and p0['combined_block_moves']<=Q.CAP
        assert p0['left']['peak']<=2_000_000
        assert tv==z['top_subtraction']
        assert (int(z['folded_value'])-tv)%P==z['final_L']
        if z['final_L']:
            assert winner is None
            winner=z
    assert winner is not None
    key=tuple(winner['id'])
    n=winner['read']['highest_norm_data']['copy_normalization']
    w=winner['read']['right_copy']
    j=key[3]
    assert w['norm']==n['original_highest_copy_gram'][j][j]==34443
    assert w['orthogonal_to_raw']==Q.T.inverse(np.asarray(n['change_matrix'],dtype=np.int64))[j].tolist()
    carry=s['carried_basis']
    C=np.asarray(carry['corrected_kernel_square'],dtype=np.int64)
    p0=list(map(tuple,old['kernel_pivots']))
    p1=list(map(tuple,carry['kernel_pivots']))
    assert p1==p0+[key] and np.array_equal(C[:-1,:-1],G)
    assert len(p1)==18
    newraw={tuple(k):v for k,v in carry['raw_cache']}
    for z in s['winner_unfolded_read']:
        assert tuple(z['id'])==key
        assert z['rows']==list(range(42,59))
        assert z['values']==newraw[key][:17]
        assert z['proof']['total_block_moves']<=Q.CAP
    assert all(newraw[k]==v for k,v in raw.items())
    assert np.array_equal(C[:,-1],newraw[key])
    assert int(W@C[:,-1]%P)==winner['final_L']==51484
    assert not (W@C[:,:-1]%P).any()
    unit=J.determinant(C,P)*8949%P
    assert unit==39152*51484%P==13524==s['combined_unit']
    assert unit==carry['unit']
    a=rhs*pow(winner['final_L'],-1,P)%P
    assert a==s['winner_coefficient_mod_prime']==61359
    c1=(np.asarray(old['kernel_coefficients'],dtype=np.int64)-Q.T.inverse(G)@C[:-1,-1]%P*a)%P
    assert carry['kernel_coefficients']==[*c1.tolist(),a]
    b0=np.array(old['btop'],dtype=np.int64)
    b1=np.array(carry['btop'],dtype=np.int64)
    assert np.array_equal((b0-b1)%P,sum((int(v-u)*tau(k) for k,u,v in zip(p0,old['kernel_coefficients'],c1,strict=True)),start=np.zeros(42,dtype=np.int64))%P)
    out=dict(schema='p05-d9-row59-unit-audit-v1',parent=SEAL,ledger=N.W.digest(u.ledger),
             exact_target_sha256=TARGET,panel=PANEL,raw_functional=W.tolist(),
             cached_sanity=len(used),new_complete=complete,new_blocked=len(tested)-complete,
             gain=winner['final_L'],gain_id=key,unit=unit,common_exact_prefix=60,
             winner_coefficient_mod_prime=a,
             peak_rss_bytes=s['rss_bytes'],seconds=s['seconds'],no_source_or_top_replay=True)
    u.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
