#!/usr/bin/env python3
"""Time sparse-host/GPU handoffs on one signed H25 field fixture."""
import argparse
import struct
import time
from pathlib import Path

import numpy as np

from run_frozen_flat30_residue_batch import julog
from run_frozen_flat_top_leading import load, put, sh


def rebase_matches(original,basis,expected):
    import torch
    p,n,k=(expected[j] for j in ('prime','columns','basis_columns'))
    assert k*(p-1)**2<2**53
    def frame(f):
        with f.open('rb') as a:
            assert struct.unpack('<8sIII',a.read(20))==(b'FKBAS001',p,n,k)
        assert f.stat().st_size==20+2*n*k
        return np.memmap(f,mode='r',dtype='<u2',offset=20,shape=(n,k))
    X,Y=frame(original),frame(basis)
    C=np.array(Y[expected['independent_identity_rows']], dtype=np.int64)
    # Both frames have the certified nullity and full column rank; agreement
    # B_new = B_reference * B_new[reference identity] proves the same span.
    Q=torch.as_tensor(C,device='cuda',dtype=torch.float64)
    with torch.inference_mode():
        for j in range(0,n,16384):
            A=torch.as_tensor(X[j:j+16384].astype(np.float64),device='cuda')
            B=torch.as_tensor(Y[j:j+16384].astype(np.float64),device='cuda')
            assert torch.equal(torch.remainder(A@Q,p),B)


def run(field, out, cutoffs):
    out.mkdir(parents=True, exist_ok=True)
    expected = load(field/'H25.basis.json')
    original = field/'H25.coo'
    baseline_hash=sh(field/'H25.basis.bin')
    assert baseline_hash==expected['basis_sha256']
    matrices=[]
    for leg, cutoff in enumerate(cutoffs):
        w=out/f'{leg:02d}-{cutoff}'
        w.mkdir()
        t=time.monotonic()
        tail=w/'tail.coo'
        plan=w/'plan.bin'
        compact=w/'compact.bin'
        basis=w/'basis.bin'
        m,n=expected['rows'],expected['columns']
        peeled=julog(w/'peel.json',field/'peel',m,n,original,cutoff,tail,plan)
        assert peeled['prime']==expected['prime']
        nnzrank=n-expected['basis_columns']-peeled['sparse_rank']
        gpu=julog(w/'sketch.json',field/'sketch',peeled['tail_rows'],peeled['tail_columns'],tail,
                  peeled['tail_columns']+128,709825,nnzrank,compact)
        assert gpu['rank_lower_bound']==nnzrank
        restored=julog(w/'restore.json',field/'restore',m,original,plan,compact,basis)
        assert restored['nonzero_original_residuals']==0
        assert restored['basis_columns']==expected['basis_columns']
        identical=restored['independent_identity_rows']==expected['independent_identity_rows']
        total=time.monotonic()-t
        check=time.monotonic()
        if identical:assert sh(basis)==baseline_hash
        else:rebase_matches(field/'H25.basis.bin',basis,expected)
        matrices.append(dict(cutoff=cutoff, wall_seconds=total, peel=peeled,
                             gpu=gpu, exact_basis_span_match=True, reference_pivot_order=identical,
                             compare_seconds=time.monotonic()-check))
        put(out/'comparison.json',dict(prime=expected['prime'], rows=m, columns=n, legs=matrices,
                                      input_sha256=sh(original), basis_sha256=baseline_hash))
        for f in (tail,plan,compact,basis):
            f.unlink()


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('field',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('cutoffs',type=int,nargs='+')
    run(**vars(p.parse_args()))
