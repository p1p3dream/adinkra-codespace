#!/usr/bin/env python3
"""Known two-dimensional kernel at the exact all-77 canonical CUDA dimensions."""
import argparse
import json
from pathlib import Path
import tempfile

import numpy as np

from audit_canonical_primal_prefix_rank import verify_rank
from audit_canonical_primal_p3_publication import PRIMES, ROW_COUNT_2, ROW_COUNT_3


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('gpu_binary',type=Path)
    ap.add_argument('--tempdir',type=Path,default=Path('/dev/shm'))
    a=ap.parse_args()
    p=PRIMES[0]
    n=ROW_COUNT_2+ROW_COUNT_3
    cols=77
    dependency={
        32:{0:(2,3),11:(p-5,7),31:(17,p-23)},
        76:{1:(1,p-1),45:(p-2,13),75:(61,109)},
    }
    pivot_cols=[c for c in range(cols) if c not in dependency]
    X=np.zeros((n,cols,2),dtype='<u4')
    for i,c in enumerate(pivot_cols):
        anchor=ROW_COUNT_2+(ROW_COUNT_3-1)*i//(len(pivot_cols)-1)
        X[anchor,c]=(c+1,p-2-c)
        X[i,c]=(c+3,2*c+1)
        X[len(pivot_cols)+i,pivot_cols[(i+5)%len(pivot_cols)]]=(c+41,13*c+41)
    basis=[]
    for c,formula in dependency.items():
        real=np.zeros(n,dtype=np.int64)
        imag=np.zeros(n,dtype=np.int64)
        witness=[(0,0)]*cols
        witness[c]=(1,0)
        for j,(u,v) in formula.items():
            xr,xi=X[:,j,0].astype(np.int64),X[:,j,1].astype(np.int64)
            real=(real+xr*u-xi*v)%p
            imag=(imag+xr*v+xi*u)%p
            witness[j]=((-u)%p,(-v)%p)
        X[:,c,0],X[:,c,1]=real,imag
        basis.append(witness)
    with tempfile.TemporaryDirectory(prefix='canonical-all77-control-',dir=a.tempdir) as work:
        out=verify_rank(X,p,list(range(cols)),a.gpu_binary.resolve(strict=True),Path(work))
    assert out['exact_finite_field_rank']==75
    assert out['pivot_ordinals']==pivot_cols and out['right_kernel_columns']==basis
    assert out['independent_full_row_kernel_residuals']==2*n
    print(json.dumps({'schema':'11d-canonical-all77-rank-shape-control-v1','prime':p,
                      'input':'synthetic, not a 77-column physical rank',
                      'expected_rank':75,'certificate':out},indent=2,sort_keys=True))


if __name__=='__main__':
    main()
