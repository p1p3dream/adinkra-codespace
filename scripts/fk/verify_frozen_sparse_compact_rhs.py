#!/usr/bin/env python3
"""Validate a two-RHS reduction through saved GPU and sparse host factors."""
import argparse
import json
from pathlib import Path
import struct
import subprocess

import numpy as np

from verify_frozen_sparse_rhs_replay import multiply, readv, sha, writev


def run(replay,original,probe,factor,sketch_receipt):
    replay=replay.resolve(strict=True)
    def call(*a):
        return json.loads(subprocess.check_output([str(replay),*(str(x) for x in a)]))
    sparse=json.loads((probe/'exact-rhs-probe.json').read_bytes())
    pre=sparse['sparse_peel']
    ss=json.loads(sketch_receipt.read_bytes())
    with factor.open('rb') as f:
        magic,p,m,n,r,npan=struct.unpack('<8sIIIII',f.read(28))
        assert magic==b'FKRANKF1'
        piv=np.fromfile(f,dtype='<i4',count=r)
        swaps=np.fromfile(f,dtype='<i4',count=r)
        w=np.fromfile(f,dtype='<i4',count=npan)
    assert p==pre['prime']==ss['prime'] and n==pre['tail_columns']==ss['columns']
    assert m==ss['sketch_rows'] and r==ss['rank_lower_bound'] and w.sum()==r
    assert pre['tail_rows']==ss['source_rows'] and len(set(map(int,piv)))==r
    _,x=readv(probe/'free-input.bin')
    free=np.setdiff1d(np.arange(n,dtype=np.int32),piv,assume_unique=True)
    free_tail=probe/'compact-free.bin'
    writev(free_tail,p,x[free])
    sketch=probe/'sketched-rhs.bin'
    mix=call('sketch',m,ss['seed'],probe/'tail-rhs.bin',sketch)
    tailout=probe/'compact-tail-solution.bin'
    cmp=call('compact',factor,sketch,free_tail,tailout)
    assert np.array_equal(readv(tailout)[1],x[:n])
    y=probe/'free-with-computed-tail.bin'
    writev(y,p,np.vstack((readv(tailout)[1],x[n:])))
    u=probe/'full-solution-from-compact.bin'
    back=call('backward',probe/'basis.plan',probe/'pivot-rhs.bin',y,u)
    assert sha(u)==sha(probe/'solution.bin')
    V=readv(u)[1];b=readv(probe/'original-rhs.bin')[1]
    assert np.array_equal(multiply(original,len(b),V,p),b)
    rec=dict(sparse_probe_sha256=sha(probe/'exact-rhs-probe.json'),factor_sha256=sha(factor),
             sketch_receipt_sha256=sha(sketch_receipt),literal_original_sha256=sha(original),
             rhs_hash=sha(probe/'original-rhs.bin'),recovered_solution_sha256=sha(u),
             sketch_replay=mix,compact_replay=cmp,sparse_backward_replay=back,
             both_rhs_full_signed_rows_verified=True,distinct_lanes=2,
             nontrivial_row_exchanges=int(np.count_nonzero(swaps!=np.arange(r))),
             scope='Reused modular factorization; free coordinates prescribed; not a prime-power lift.')
    (probe/'compact-rhs-probe.json').write_text(json.dumps(rec,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('replay','original','probe','factor','sketch_receipt'):p.add_argument(k,type=Path)
    run(**vars(p.parse_args()))
