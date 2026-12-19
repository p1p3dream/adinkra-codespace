#!/usr/bin/env python3
"""Check reusable nonhomogeneous peeling on the actual modular root matrix."""
import argparse
import hashlib
import json
from pathlib import Path
import struct
import subprocess

import numpy as np


def sha(f):
    with f.open('rb') as o:
        return hashlib.file_digest(o,'sha256').hexdigest()


def readv(f):
    with f.open('rb') as s:
        magic,p,m,k=struct.unpack('<8sIII',s.read(20))
        assert magic==b'FKRHSI01'
        y=np.fromfile(s,dtype='<u2')
    assert y.size==m*k and y.max(initial=0)<p
    return p,y.reshape(m,k)


def writev(f,p,x):
    assert x.min(initial=0)>=0 and x.max(initial=0)<p
    with f.open('wb') as s:
        s.write(struct.pack('<8sIII',b'FKRHSI01',p,*x.shape))
        x.astype('<u2').tofile(s)


def multiply(coo,m,x,p):
    with coo.open('rb') as f:
        magic,n=struct.unpack('<8sQ',f.read(16)); assert magic==b'FKRCOO01'
        C=np.fromfile(f,dtype='<u8')
    assert n==len(C) and n*(p-1)**2<2**63
    r=np.zeros((m,x.shape[1]),dtype=np.int64)
    for z in np.array_split(C,max(1,(len(C)+131071)//131072)):
        a=z>>16;c=(z&65535).astype(np.int64);assert np.all(c<p)
        assert np.all(a//m<len(x))
        np.add.at(r,(a%m).astype(np.int64),x[a//m].astype(np.int64)*c[:,None])
    return r%p


def run(peel,replay,original,basis,oldtail,out,cutoff):
    out.mkdir(parents=True,exist_ok=True)
    peel,replay=peel.resolve(strict=True),replay.resolve(strict=True)
    with basis.open('rb') as f:
        magic,p,n,width=struct.unpack('<8sIII',f.read(20))
    B=json.loads(basis.with_suffix('.json').read_bytes())
    assert magic==b'FKBAS001' and B['columns']==n and B['prime']==p
    m=B['rows']
    tail,plan,trace=(out/n for n in ('tail.coo','basis.plan','rhs.trace'))
    def cmd(*args):
        return json.loads(subprocess.check_output([str(x) for x in args]))
    result=cmd(peel,m,n,original,cutoff,tail,plan,trace)
    assert result['prime']==p
    assert sha(tail)==sha(oldtail) and sha(plan)==sha(oldtail.with_suffix('.plan'))
    with plan.open('rb') as f:
        magic,k,N,r,v=struct.unpack('<8sIIII',f.read(24))
        assert (magic,k,N)==(b'FKPEEL01',p,n) and v==result['tail_columns']
        for _ in range(r):
            _,nterm=struct.unpack('<II',f.read(8)); f.seek(8*nterm,1)
        free=np.fromfile(f,dtype='<u4'); assert len(free)==n-r
    original_rhs,pivrhs,tailrhs,free_input,solution=(out/k for k in
        ('original-rhs.bin','pivot-rhs.bin','tail-rhs.bin','free-input.bin','solution.bin'))
    x=np.random.default_rng(735811).integers(0,p,size=(n,2),dtype=np.uint16)
    y=multiply(original,m,x,p)
    writev(original_rhs,p,y);writev(free_input,p,x[free])
    fw=cmd(replay,'forward',trace,original_rhs,pivrhs,tailrhs)
    assert fw['row_updates']==result['row_updates']
    z=multiply(tail,result['tail_rows'],x[free[:v]],p)
    assert np.array_equal(readv(tailrhs)[1],z)
    bw=cmd(replay,'backward',plan,pivrhs,free_input,solution)
    assert np.array_equal(readv(solution)[1],x)
    assert np.array_equal(multiply(original,m,readv(solution)[1],p),y)

    # Change an actual pivot RHS. The triangular solve still returns a
    # vector; independent substitution must reject it.
    bad=out/'bad-pivrhs.bin'
    U=readv(pivrhs)[1];U[-1,0]=(int(U[-1,0])+1)%p
    writev(bad,p,U)
    wrong=out/'bad-solution.bin'
    cmd(replay,'backward',plan,bad,free_input,wrong)
    failures=int(np.count_nonzero(multiply(original,m,readv(wrong)[1],p)!=y))
    assert failures>0
    result=dict(sparse_peel=result,forward_replay=fw,backward_replay=bw,
                comparison_scope='Actual signed root matrix reduced at this field; nonhomogeneous RHS with known free values.',
                tail_bytes_identical=True,plan_bytes_identical=True,all_tail_RHS_entries_match=True,
                recovered_planted_solution=True,full_original_equations_verified=True,
                mutated_pivot_RHS_detected_rows=failures,
                input_sha256={k.name:sha(k) for k in (original,oldtail,plan,trace,original_rhs,solution)})
    (out/'exact-rhs-probe.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('peel','replay','original','basis','oldtail','out'):
        a.add_argument(k,type=Path)
    a.add_argument('cutoff',type=int)
    a=a.parse_args()
    run(**vars(a))
