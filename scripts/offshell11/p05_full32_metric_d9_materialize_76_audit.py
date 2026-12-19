#!/usr/bin/env python3
"""Audit literal natural 76-row carry and its stored new-row pivot reads."""
from argparse import ArgumentParser
from pathlib import Path
import json

import numpy as np

from p05_full32_metric_d9_materialize_76 import (
    A,J,N,P,Q,TARGET,load_fixed,NEXT_IDS,NEWU,SEAL,START,END,LAMBDA,D)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('ledger',type=Path)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    x=A.load(a.ledger)
    assert x['target_sha256']==TARGET and x['parent_proof']==SEAL and x['folded_unit76']==NEWU
    _,b,m,_=load_fixed()
    old={tuple(k):v for k,v in b['raw_cache']}
    raw={tuple(k):v for k,v in x['raw_cache']}
    rights={tuple(v['id']):v for v in x['shared_right_columns']}
    ids,ip,Tc,_=N.top_system()
    top=[ids[j] for j in ip]
    off={k:i for i,k in enumerate(ids)}
    def tau(k):
        return Tc[:,off[k]] if len(k)<5 else np.zeros(42,dtype=np.int64)
    def col(k):
        u=np.asarray(raw[k][:34],dtype=np.int64)
        for j in np.flatnonzero(tau(k)):
            u=(u-int(tau(k)[j])*np.asarray(raw[top[j]][:34],dtype=np.int64))%P
        return u
    seen=set()
    for v in x['literal_reads']:
        k=tuple(v['id']);j=v['row']
        assert k in NEXT_IDS and (k,j) not in seen and START<=j<END
        assert k not in old or j-START>=len(old[k]) or old[k][j-START] is None
        assert raw[k][j-START]==v['value']
        rr=rights[k]
        assert rr['pre_moves']==sum(rr['compression']['arithmetic_work'])
        assert rr['pre_moves']+rr['shared_right']['moves']+v['left']['moves']==v['single_transaction_moves']<=Q.CAP
        if rr['norm'] is not None:
            assert rr['shared_right']['norm_inverse']==pow(rr['norm'],-1,P)
        assert rr['abstract_gram_work']<=Q.CAP
        seen.add((k,j))
    keep=m['carried_basis']
    out=dict(schema='p05-d9-materialized-76-audit-v1',materialized=N.W.digest(a.ledger),
             target_sha256=TARGET,folded_unit76=NEWU,lit_count=len(seen),
             checked_new_cells_through75=sum(j<76 for k,j in seen),
             checked_preload_cells_76_to79=sum(j>=76 for k,j in seen),
             earlier_sources_untouched=True)
    if x['panel_passed_by_unit']:
        assert all((k,j) in seen for k in NEXT_IDS for j in range(42,76))
        c=x['carried_basis']
        kk=list(map(tuple,c['kernel_pivots']))
        assert kk==list(map(tuple,keep['kernel_pivots']))+NEXT_IDS
        G=np.asarray([col(k) for k in kk],dtype=np.int64).T
        assert G.tolist()==c['corrected_kernel_square'] and J.determinant(G,P)*8949%P==c['unit']==NEWU
        kp=np.asarray(keep['corrected_kernel_square'],dtype=np.int64)
        assert G[:30,:30].tolist()==kp.tolist()
        R=(G[30:,30:]-G[30:,:30]@Q.T.inverse(kp)%P@G[:30,30:])%P
        assert R.tolist()==x['projected_4by4']
        assert (R[3,3]-D*R[1,3]-LAMBDA*R[0,3])%P==4563
        d0=np.r_[np.zeros(30,dtype=np.int64),b['residual_after_old_witness']]
        delta=np.asarray(c['kernel_coefficients'],dtype=np.int64)-np.r_[keep['kernel_coefficients'],[0]*4]
        assert np.array_equal(G@delta%P,d0)
        dt=np.asarray(c['btop'],dtype=np.int64)-np.asarray(keep['btop'],dtype=np.int64)
        assert not ((dt+sum((int(v)*tau(k) for v,k in zip(delta,kk,strict=True)),
                           start=np.zeros(42,dtype=np.int64)))%P).any()
        out.update(natural_76=True,unit=NEWU,projected_4by4=R.tolist(),
                   literal_bottom_and_top_delta_verified=True,raw_next_block_ready=not x['later_rows_preload_blockers'])
    else:
        out.update(natural_76=False,blocker=x['blocker'])
    a.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
