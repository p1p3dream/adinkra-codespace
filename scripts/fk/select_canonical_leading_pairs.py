#!/usr/bin/env python3
"""Find an exact small momentum-pair projection of the published leading matrix."""

import argparse
import hashlib
from pathlib import Path
import struct

import numpy as np

from audit_canonical_primal_p3_publication import PRIMES
from audit_canonical_primal_prefix_rank import rowminor
from export_primal_p2_rank_rows import ROWS, collect, load
from run_frozen_flat_top_leading import put, sh


def eliminate(data,p):
    a=data.astype(np.int64,copy=True)
    rows=list(range(len(a)))
    piv=[]
    for col in range(a.shape[1]):
        k=len(piv)
        ids=np.flatnonzero(np.any(a[k:,col]!=0,axis=1))
        if not len(ids):continue
        j=k+int(ids[0])
        a[[k,j]]=a[[j,k]]
        rows[k],rows[j]=rows[j],rows[k]
        x,y=map(int,a[k,col])
        inv=pow((x*x+y*y)%p,-1,p)
        x,y=x*inv%p,-y*inv%p
        c,d=a[k,col:].T.copy()
        u=(c*x-d*y)%p;v=(d*x+c*y)%p
        c,d=a[k+1:,col].T.copy()
        a[k+1:,col:,0]=(a[k+1:,col:,0]-c[:,None]*u+d[:,None]*v)%p
        a[k+1:,col:,1]=(a[k+1:,col:,1]-c[:,None]*v-d[:,None]*u)%p
        piv.append(col)
        if len(piv)==len(a):break
    return piv,rows[:len(piv)]


def choose(matrix,p,tile_set):
    count=matrix.shape[1]
    taken=[];basis=[];choices=[]
    while len(basis)<count:
        best=(-1,None,None,None)
        for pair in range(66):
            if pair in taken:continue
            batch=[*basis,*tile_set[pair]]
            cols,ids=eliminate(matrix[batch],p)
            cand=(len(cols),pair,[batch[i] for i in ids],cols)
            if cand[0]>best[0]:best=cand
            if cand[0]==count:break
        assert best[0]>len(basis),'no momentum-pair span extension'
        size,pair,basis,cols=best
        taken.append(pair)
        choices.append(dict(pair=pair,rank_after=size))
    assert len(cols)==count
    minor,right=rowminor(matrix[basis],cols,p)
    assert not right
    return dict(pairs=taken,choices=choices,row_ids=basis,selected_minor=list(minor),
                exact_finite_field_rank=count,columns=count)


def run(prior,out):
    z=load(prior)
    base=Path(z['legacy_root'])
    M=load(base/'probe-output/p3-production-manifest.json')
    assert z['manifest_sha256']==M['manifest_sha256']
    groups=[]
    for label,d in z['groups'].items():
        g=int(label)
        f=Path(d['root'])/f'probe-output/jobs/p3-g{g}-mp012/checkpoint.json'
        assert sh(f)==d['checkpoint_sha256']
        c=load(f)
        s=load(f.with_name('status.json'))
        assert s['event']=='terminal' and s['state']=='succeeded'
        groups.append((c,s['result']))
    proof={}
    rows=np.arange(ROWS,dtype=np.int64)
    assert ROWS==6*66*64
    layer=(rows//64)%66
    tile_set=[rows[layer==i].tolist() for i in range(66)]
    basis=set()
    for p in PRIMES:
        v=collect(M,groups,p)
        src=z['rank_results'][str(p)]
        ords=sorted(v)
        assert ords==src['ordinals']
        mat=np.stack([np.frombuffer(v[j],dtype='<u4').reshape(ROWS,2) for j in ords],axis=1)
        h=hashlib.sha256(struct.pack(f'<3I{len(ords)}I',p,ROWS,len(ords),*ords))
        h.update(mat.tobytes())
        assert h.hexdigest()==src['rank_checks']['leading']['matrix_sha256']
        evidence=choose(mat,p,tile_set)
        basis.update(evidence['pairs'])
        proof[str(p)]=evidence
    put(out,dict(schema='11d-canonical-leading-momentum-pair-projection-v1',
        source_receipt_sha256=sh(prior),covered_ordinals=z['rank_results'][str(PRIMES[0])]['ordinals'],
        complete_pair_row_count=len(basis)*384,pairs=sorted(basis),proof_by_prime=proof,
        full_77_column_claim=False,cubic_claim=False,physical_claim=False))


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('prior',type=Path);a.add_argument('out',type=Path)
    run(**vars(a.parse_args()))
