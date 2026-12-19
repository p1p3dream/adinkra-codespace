#!/usr/bin/env python3
"""Join the complete through-D25 device rows and select actual pivot probes."""
import argparse
import json
from pathlib import Path
import subprocess

import numpy as np

from reconstruct_frozen_Maxwell_degree31 import crt,independent,metric_rows,modvec
from transport_frozen_Maxwell_receivers import digest

BANDS=(('D29','E29','Metric26','Metric24'),('D27','E27'),('D25','E25'))


def upper(prior,R28,metric,out):
    d=json.loads((prior/'exact-first-descendant.json').read_text())
    E=json.loads((prior/'verified-Euler.json').read_text())
    assert E['exact_first_descendant_sha256']==digest(prior/'exact-first-descendant.json')
    assert E['Rarita_Euler_contained_in_unchanged_descendant_row_space']
    W=json.loads((prior/'CRT-capacity.json').read_text())
    keys,a,b,_,__,files=crt(prior/'CRT',prior,W)
    i=[int(np.searchsorted(keys,k)) for k in d['descendant_selected_rows']]
    assert list(keys[i])==d['descendant_selected_rows']
    x=[list(zip(a[j],b[j],strict=True)) for j in i]
    t=list(metric_rows(R28,metric))
    m,_=independent(map(modvec,t),9)
    assert len(m)==9 and len(i)==4
    M=x+[t[k] for k in m]
    assert len(independent(map(modvec,M))[0])==13
    out.write_text(json.dumps(dict(schema='11d-Maxwell-complete-exact-upper-row-basis-176-v1',
         rows=[[[str(p),str(q)] for p,q in row] for row in M],
         full_char_zero_basis_rows=len(M),source_columns=71,
         parity='New cubic or lower-grade inputs do not change the above-degree-29 matter or above-degree-26 metric rows.',
         stages=dict(upper_descendant=digest(prior/'exact-first-descendant.json'),Euler=digest(prior/'verified-Euler.json'),
                     R28=digest(R28),upper_metric=digest(metric)),rank_mod257=13),indent=2)+'\n')
    print('verified 13 exact upper rows',flush=True)


def field(root,packet,weights,upper_rows,old,out):
    D=json.loads((root/'device.json').read_text())
    z=root/'rows.npz'
    assert D['residue_sha256']==digest(z)
    assert D['packet_sha256']==digest(packet/'packet.json') and D['weighted_sha256']==digest(weights)
    p,i,E=D['prime'],D['i_residue'],D['columns']
    assert p==257 and i==16 and E==176 and D['max_dot_bound']<2**24
    A=np.load(z)
    M=np.load(old)
    U=json.loads(upper_rows.read_text())
    assert U['source_columns']==71
    x=np.zeros((len(U['rows']),176),dtype=np.uint16)
    x[:,:71]=[modvec([(int(a),int(b)) for a,b in r],p,i) for r in U['rows']]
    B=[x]
    labels=[['upper',j] for j in range(len(x))]
    ends=[]
    qdict={}
    for group in BANDS:
        for k in group:
            y=A[k].astype(np.int64)%p
            assert y.shape[1]==176 and np.array_equal(y[:,:71],M[k].astype(np.int64)%p),k
            hit=np.flatnonzero(np.any(y,axis=1))
            B.append(y[hit].astype(np.uint16))
            labels.extend([k,int(j)] for j in hit)
            qdict[k]=dict(available_rows=len(y),nonzero_rows=len(hit),unchanged_71_column_prefix=True)
        ends.append(len(labels))
    top=A['A3'][0].astype(np.int64)%p
    assert np.array_equal(top[:71],M['A3'][0].astype(np.int64)%p) and not top[71:].any()
    top=top.astype(np.uint16)[None,:]
    full=np.concatenate(B)
    assert len(full)==len(labels) and top.any()
    out.mkdir(parents=True,exist_ok=True)
    U0=out/'constraint.u16c'
    U1=out/'with-top.u16c'
    full.astype('<u2',copy=False).tofile(U0)
    np.r_[top,full].astype('<u2',copy=False).tofile(U1)
    H=dict(schema='11d-Maxwell-176-D25-CUDA-rank-plan-v1',
         prime=p,imag=i,source_columns=176,field_rows=digest(z),upper_sha256=digest(upper_rows),
         old_prefix_rows_sha256=digest(old),labels=labels,cutoffs=ends,raw_row_counts=qdict,
         top_normalization_row=top[0].tolist(),constraint_sha256=digest(U0),with_top_sha256=digest(U1))
    (out/'rank-plan.json').write_text(json.dumps(H,separators=(',',':'))+'\n')
    print('joined authenticated through-D25 row counts',ends,flush=True)


def seal(out):
    Z=json.loads((out/'rank-plan.json').read_text())
    X=[]
    for k in ('constraint','with-top'):
        report,pivots=map(json.loads,(out/(k+'.log')).read_text().splitlines())
        assert report['prime']==257 and report['rows']==176
        p=len(Z['labels'])+(k=='with-top')
        assert report['columns']==p and len(pivots)==report['rank'] and sorted(set(pivots))==pivots
        X.append((report,pivots))
    a,b=X[0][1],X[1][1]
    assert b[0]==0
    ranks=[]
    for degree,j in zip((29,27,25),Z['cutoffs'],strict=True):
        base=[r for r in a if r<j]
        lifts=[r for r in b if r<j+1]
        ranks.append(dict(descendant_down_to=degree,constraint_rank=len(base),
                          augmented_rank=len(lifts),normalized_solvable_mod257=len(lifts)>len(base)))
        print('degree',degree,'ranks',len(base),len(lifts),flush=True)
    result=dict(schema='11d-Maxwell-176-complete-mod257-through-D25-v1',
        rank_plan_sha256=digest(out/'rank-plan.json'),finite_field_results=ranks,
        actual_constraint_pivot_rows=[Z['labels'][a0] for a0 in a],
        actual_augmented_pivot_rows=[Z['labels'][j-1] if j else ['top',0] for j in b],
        device_receipts=[r for r,_ in X],
        scope='Exact over F257 only. Characteristic-zero relations or witnesses require independently bounded replay.')
    (out/'joined-ranks.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    q=p.add_subparsers(dest='command',required=True)
    u=q.add_parser('upper')
    for k in ('prior','R28','metric','out'):u.add_argument(k,type=Path)
    f=q.add_parser('field')
    for k in ('root','packet','weights','upper_rows','old','out'):f.add_argument(k,type=Path)
    s=q.add_parser('seal');s.add_argument('out',type=Path)
    a=p.parse_args()
    if a.command=='upper':upper(a.prior,a.R28,a.metric,a.out)
    elif a.command=='field':field(a.root,a.packet,a.weights,a.upper_rows,a.old,a.out)
    else:seal(a.out)
