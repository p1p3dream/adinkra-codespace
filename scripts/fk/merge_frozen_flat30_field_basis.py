#!/usr/bin/env python3
"""Merge a verified F257 degree-three basis with earlier literal inputs."""
import argparse
import struct
from pathlib import Path

import numpy as np

from run_frozen_flat_top_leading import load,put,sh


def run(earlier,third,kernel,out,prime=257,compressed=True):
    assert 257<=prime<=32749 and prime%4==1
    a=earlier/'exact-leading-sources.npz'; meta=load(earlier/'exact-leading-sources.json')
    assert sh(a)==meta['source_sha256']
    layout=load(third/'layout.json')
    assert layout['minimum_source_momentum_degree']==layout['maximum_source_momentum_degree']==3
    previous=np.load(a); start=previous['X']%prime
    X=[start.astype(np.uint16)]; keys=[previous['source_keys']]
    B=[]
    for z in layout['leading_source_anchor_cases']:
        name=z['name']; v=kernel/(name+'.basis.bin'); e=kernel/(name+'.basis.json')
        r=load(e); n=z['columns']; k=z['independent_Hom_dimension']
        assert r.get('prime',257)==prime
        assert r.get('stage257_sha256',r['input_sha256'])==z['sha256'] and r['basis_sha256']==sh(v)
        assert [r[x] for x in ('rows','columns','basis_columns','nonzero_original_residuals')]==[
            z['rows'],n,k,0]
        c=third/(name+'-coordinates.bin'); assert sh(c)==z['source_coordinates_sha256']
        labels=np.fromfile(c,dtype='<u4').reshape(n,2)
        with v.open('rb') as f:
            assert struct.unpack('<8sIII',f.read(20))==(b'FKBAS001',prime,n,k)
            data=np.fromfile(f,dtype='<u2').reshape(n,k)
        unit=r['independent_identity_rows']
        assert len(unit)==k and np.array_equal(data[unit],np.eye(k,dtype=np.uint16))
        assert data.max()<prime
        keys.append(np.column_stack((labels,np.full(n,z['scalar'],dtype=np.uint32))))
        X.append(data)
        B.append(dict(case=name,dimension=k,basis_sha256=sh(v),report_sha256=sh(e)))
    nx=sum(x.shape[0] for x in X); ny=sum(x.shape[1] for x in X)
    x=np.zeros((nx,ny),dtype=np.uint16); i=j=0
    for y in X:
        n,k=y.shape; x[i:i+n,j:j+k]=y;i+=n;j+=k
    key=np.concatenate(keys)
    assert len(set(map(tuple,key.tolist())))==nx
    save=np.savez_compressed if compressed else np.savez
    save(out,source_keys=key,X=x)
    put(out.with_suffix('.json'),dict(columns=ny,coordinates=nx,prime=prime,
        scope='Only the fixed residue field. No characteristic-zero source basis asserted.',
        input_sha256={'earlier_basis':sh(a),'third_layout':sh(third/'layout.json')},
        sources=B,source_sha256=sh(out)))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('earlier','third','kernel','out'):p.add_argument(k,type=Path)
    p.add_argument('--prime',type=int,default=257)
    run(**vars(p.parse_args()))
