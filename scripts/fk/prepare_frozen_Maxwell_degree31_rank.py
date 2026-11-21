#!/usr/bin/env python3
"""Join an exact GPU replay to the metric constraints and the normalization row."""

import argparse
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from seal_corrected_line_generic_cubic_origin import coo
from transport_frozen_Maxwell_receivers import digest


def rank_rows(z,p):
    mat=np.asarray(z,dtype=np.int64).copy()%p
    r=0
    pivots=[]
    for j in range(mat.shape[1]):
        hit=np.flatnonzero(mat[r:,j])
        if not len(hit):
            continue
        i=int(hit[0])+r
        mat[[i,r]]=mat[[r,i]]
        mat[r,j:]=mat[r,j:]*pow(int(mat[r,j]),-1,p)%p
        mat[r+1:,j:]=(mat[r+1:,j:]-mat[r+1:,j,None]*mat[r,j:])%p
        r+=1
        pivots.append(j)
    return r,pivots


def to_device(out,M):
    return coo(out,[{int(k):int(v[k]) for k in np.flatnonzero(v)} for v in M.T],len(M))


def run(run_path,metric,upper,out):
    rep=json.loads((run_path/'device.json').read_text())
    p,i=rep['prime'],rep['i_residue']
    z=run_path/'degree31-residues.npz'
    assert rep['residues_sha256']==digest(z)
    r=np.load(z)
    y=r['values'].astype(np.int64)%p
    assert y.shape[1]==71
    m=json.loads(metric.read_text())
    u=json.loads(upper.read_text())
    x=[]
    for seq in (m['exact_scaled_word_rows'],u['exact_nonzero_rows']):
        for row in seq:
            v=np.zeros(71,dtype=np.int64)
            for j,(b,c) in row[-1].items():
                v[int(j)]=(int(b)+i*int(c))%p
            x.append(v)
    w=np.asarray(x,dtype=np.int64)
    a=r['A3_top'][tuple(combinations(range(11),3)).index((1,3,5))].astype(np.int64)%p
    # Old witness used 18 f1 + f2 in the integer input frame.
    assert int(a[1]*18+a[2])%p==53760%p
    bad=(18*y[:,1]+y[:,2])%p
    first=np.flatnonzero(bad)
    same=np.concatenate((y,w))
    indices=np.flatnonzero(np.any(same,axis=1))
    combo=same[indices]
    augmented=np.concatenate((combo,a[None,:]))
    out.mkdir(parents=True,exist_ok=True)
    ranks={k:rank_rows(M,p)[0] for k,M in (
        ('descendant',y),('metric',w),('joint',combo),('joint_and_normalization',augmented))}
    matrix={}
    if p==257:
        for k,M in (('joint',combo),('joint_and_normalization',augmented)):
            matrix[k]=to_device(out/(k+'.coo'),M)
    note=dict(schema='11d-frozen-Maxwell-degree31-joined-field-v1',prime=p,i_residue=i,
        inputs=dict(device=digest(run_path/'device.json'),R28=digest(metric),upper_metric=digest(upper)),
        ranks=ranks,matrices=matrix,normalization_form=[1,3,5],normalization_row=a.tolist(),
        old_metric_free_witness_nonzero_descendant_rows=len(first),
        old_witness_first_nonzero=None if not len(first) else [int(r['indices'][first[0]]),int(bad[first[0]])],
        scope='Exact in the stated finite field; the characteristic-zero rank has not been inferred.')
    (out/'joined-field.json').write_text(json.dumps(note,indent=2,sort_keys=True)+'\n')
    print(ranks,'old witness residual',len(first),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('run','metric','upper_metric','out'):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    run(a.run,a.metric,a.upper_metric,a.out)
