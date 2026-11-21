#!/usr/bin/env python3
"""Convert only the legacy scalar matter columns to the typed scale convention."""
import argparse
import json
from pathlib import Path
import os
import shutil

import numpy as np

from run_g27_cartan_stonkbot import publish
from verify_descendant_prolongation_certificate import sha


def main():
    a=argparse.ArgumentParser(description=__doc__)
    for name in ('plan','legacy_manifest','legacy_directory','new_manifest','new_directory'):
        a.add_argument(name,type=Path)
    z=a.parse_args()
    P={tuple(q['doubled_weight']):q for q in json.loads(z.plan.read_bytes())['blocks']}
    X=json.loads(z.legacy_manifest.read_bytes())
    assert not X.get('scale_bank_uses_typed_metric_normalization')
    p=X['prime'];I=X.get('imaginary_unit',next(i for i in range(1,p) if i*i%p==p-1))
    factor=11*I*pow(2,-1,p)%p
    rows=[]
    z.new_directory.mkdir(parents=True,exist_ok=True)
    for q in X['blocks']:
        w=tuple(q['doubled_weight']);r=P[w]
        m,n,h,s=(r[k] for k in ('rows','columns','metric_rows','scale_columns'))
        assert (m,n,h)==(q['rows'],q['columns'],q['metric_rows']) and 0<=s<=n
        f=z.legacy_directory/q['file'];g=z.new_directory/q['file']
        assert sha(f)==q['sha256']
        if g.exists():raise FileExistsError(g)
        if s and h<m:
            shutil.copyfile(f,g)
            A=np.memmap(g,mode='r+',dtype='<u2',shape=(m,n))
            A[h:,n-s:]=(A[h:,n-s:].astype(np.int64)*factor)%p
            A.flush()
            nnz=int(np.count_nonzero(A))
        else:
            os.link(f,g)
            nnz=q['nnz']
        assert nnz==q['nnz'],(w,nnz,q['nnz'])
        rows.append({**q,'sha256':sha(g),'scale_columns':s,'legacy_matrix_sha256':q['sha256']})
    publish(z.new_manifest,{**X,'schema':'11d-frozen-timelike-literal-Cartan-stage-v2',
                            'scale_bank_uses_typed_metric_normalization':True,'imaginary_unit':I,
                            'legacy_staging_receipt_sha256':sha(z.legacy_manifest),'blocks':rows})


if __name__=='__main__':
    main()
