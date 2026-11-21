#!/usr/bin/env python3
"""Stage exact literal dense rank inputs and verify an exported field lift."""
import argparse
import struct
from pathlib import Path

import numpy as np

from run_frozen_flat_top_leading import load,put,sh


def stage(out):
    d=load(out/'band-device.json'); p=d['prime']; i=d['imag']
    m=out/f'band-mod{p}.npz'; assert sh(m)==d['output_sha256']
    f=out/'band-stage.json'; s=load(f)
    assert d['input_sha256']==sh(f)
    z=out/'operands.npz'; assert sh(z)==s['output_sha256'][z.name]
    P=np.load(m); A,M=P['A3'],P['metric']
    U=np.load(z)['rhs']
    n=A.shape[1]; rows=len(M)+len(A)
    assert n==M.shape[1]==s['sources'] and len(U)==len(A)
    c=out/'coeff.u16c'; b=out/'augmented.u16c'
    v=np.r_[np.zeros(len(M),dtype=np.int32),(U[:,0]+i*U[:,1])%p].astype('<u2')
    # Write one band column slab at a time rather than densifying a second
    # host matrix. The two files share byte-identical coefficient columns.
    with c.open('wb') as f,b.open('wb') as g:
        for j in range(0,n,16):
            t=np.concatenate((M[:,j:j+16].T,A[:,j:j+16].T),axis=1).astype('<u2')
            t.tofile(f);t.tofile(g)
        v.tofile(g)
    put(out/'dense-inputs.json',dict(rows=rows,columns=n,prime=p,
         source_row_sha256=sh(m),files={q.name:sh(q) for q in (c,b)}))


def verify(out):
    S=load(out/'dense-inputs.json');R=load(out/'literal-kernel.json')
    n,m,p=S['columns'],S['rows'],S['prime']; k=R['basis_columns']
    x=out/'literal-kernel.bin'; u=out/'augmented.u16c'
    assert R['columns']==n+1 and R['rows']==m and R['prime']==p
    assert sh(u)==S['files'][u.name]
    with x.open('rb') as f:
        assert struct.unpack('<8sIII',f.read(20))==(b'FKBAS001',p,n+1,k)
        X=np.fromfile(f,dtype='<u2').reshape(n+1,k)
    js=np.flatnonzero(X[-1]); assert len(js)==1 and X[-1,js[0]]==1
    a=(-X[:-1,js[0]].astype(np.int32))%p
    assert (p-1)**2*n<2**31
    U=np.memmap(u,mode='r',dtype='<u2',shape=(n+1,m))
    for i in range(0,m,4096):
        B=U[:,i:i+4096].T.astype(np.int32)
        assert not np.any((B[:,:-1]@a-B[:,-1])%p)
    put(out/'dense-witness.json',dict(prime=p,rows=m,verified_zero_residual=True,
        coefficients=a.tolist(),nonzero_source_coefficients=int(np.count_nonzero(a)),
        input_sha256={z.name:sh(z) for z in (x,out/'dense-inputs.json',out/'literal-kernel.json')},
        characteristic_zero_claim=False))


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('action',choices=('stage','verify'));a.add_argument('out',type=Path)
    z=a.parse_args();globals()[z.action](z.out)
