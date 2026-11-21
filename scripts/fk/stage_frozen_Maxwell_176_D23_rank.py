#!/usr/bin/env python3
"""Append the complete degree-23 rows to the authenticated cubic Maxwell rank test."""
import argparse
from fractions import Fraction
from hashlib import file_digest
from pathlib import Path
import json

import numpy as np


def sha(path):
    with path.open('rb') as f:
        return file_digest(f,'sha256').hexdigest()


def read(path):
    return json.loads(path.read_text())


def prepare(d25,d23,packet,weights,candidate,out):
    a=read(d25/'rank-plan.json')
    r=read(d25/'joined-ranks.json')
    assert r['rank_plan_sha256']==sha(d25/'rank-plan.json')
    b=read(d23/'device.json')
    assert b['residue_sha256']==sha(d23/'rows.npz')
    assert b['packet_sha256']==sha(packet/'packet.json') and b['weighted_sha256']==sha(weights)
    p,i=b['prime'],b['i_residue']
    assert p==a['prime']==257 and i==a['imag']==16 and b['columns']==176
    assert b['max_dot_bound']<2**24
    d=d25/'constraint.u16c'
    assert a['constraint_sha256']==sha(d)
    orig=np.memmap(d,mode='r',dtype='<u2',shape=(len(a['labels']),176))
    manifest={tuple(r):k for k,r in enumerate(a['labels'])}
    base=r['actual_constraint_pivot_rows']
    assert len(base)==r['finite_field_results'][-1]['constraint_rank']==87
    prior=orig[[manifest[tuple(q)] for q in base]]
    old=np.load(d25/'out257/rows.npz')
    data=np.load(d23/'rows.npz')
    for k in ('A3','D29','D27','D25','E29','E27','E25','Metric26','Metric24'):
        x,y=old[k],data[k]
        assert np.array_equal(x,y[:len(x)]),(k,x.shape,y.shape)
    V=np.zeros(176,dtype=np.int64)
    def mod(t):
        q=Fraction(t)
        return q.numerator*pow(q.denominator,-1,p)%p
    for j,x,y in read(candidate)['candidate']:
        V[j]=(mod(x)+i*mod(y))%p
    # No previous field is allowed to pass only by reconstruction.
    assert not np.any(prior.astype(np.int64)@V%p)
    matrices=[prior]
    labels=list(base)
    rows={}
    for k in ('D23','E23'):
        X=data[k].astype(np.int64)%p
        assert X.shape[1]==176
        q=np.flatnonzero(np.any(X,axis=1))
        matrices.append(X[q].astype(np.uint16))
        labels.extend([k,int(j)] for j in q)
        residual=X@V%p
        hit=np.flatnonzero(residual)
        rows[k]=dict(all_rows=len(X),nonzero_rows=len(q),candidate_residual_count=len(hit),
                     first_candidate_residual=None if not len(hit) else [int(hit[0]),int(residual[hit[0]])])
    M=np.concatenate(matrices)
    top=np.asarray(a['top_normalization_row'],dtype=np.uint16)
    out.mkdir(parents=True,exist_ok=True)
    M.astype('<u2').tofile(out/'constraint23.u16c')
    np.vstack((top,M)).astype('<u2').tofile(out/'with-top23.u16c')
    info=dict(schema='11d-Maxwell-176-new-physical-D23-rank-plan-v1',
        prime=p,imag=i,labels=labels,old_verified_rank=87,new_rows=rows,
        complete_upper_rows_equal=True,top_equal=True,
        inputs=dict(previous_rank=sha(d25/'joined-ranks.json'),packet=b['packet_sha256'],
                    complete_new_rows=b['residue_sha256'],candidate=sha(candidate)),
        hashes={k:sha(out/(k+'.u16c')) for k in ('constraint23','with-top23')})
    (out/'rank-plan23.json').write_text(json.dumps(info,separators=(',',':'))+'\n')
    print('added literal D23/E23 rows',rows,flush=True)


def seal(root):
    P=read(root/'rank-plan23.json')
    N=len(P['labels'])
    data=[]
    for k in ('constraint23','with-top23'):
        a,p=map(json.loads,(root/(k+'.log')).read_text().splitlines())
        assert sorted(set(p))==p and a['rows']==176 and a['prime']==257
        assert a['columns']==N+int(k=='with-top23') and a['rank']==len(p)
        data.append((a,p))
    (a,p),(b,q)=data
    assert a['rank']>=87 and b['rank'] in (a['rank'],a['rank']+1)
    R=dict(schema='11d-Maxwell-176-complete-mod257-through-D23-v1',
        constraint_rank=a['rank'],augmented_rank=b['rank'],
        normalized_solvable_mod257=b['rank']>a['rank'],
        new_rows=P['new_rows'],rank_plan_sha256=sha(root/'rank-plan23.json'),
        actual_constraint_pivot_rows=[P['labels'][j] for j in p],
        actual_augmented_pivot_rows=[P['labels'][j-1] if j else ['top',0] for j in q],
        device_receipts=[a,b],scope='Complete cubic source through degree 23 over F257; no characteristic-zero exclusion or existence inferred.')
    (root/'joined-ranks23.json').write_text(json.dumps(R,indent=2,sort_keys=True)+'\n')
    print('D23 rank',a['rank'],b['rank'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    c=p.add_subparsers(dest='action',required=True)
    a=c.add_parser('prepare')
    for k in ('d25','d23','packet','weights','candidate','out'):a.add_argument(k,type=Path)
    a=c.add_parser('seal');a.add_argument('out',type=Path)
    ns=p.parse_args()
    if ns.action=='prepare':prepare(ns.d25,ns.d23,ns.packet,ns.weights,ns.candidate,ns.out)
    else:seal(ns.out)
