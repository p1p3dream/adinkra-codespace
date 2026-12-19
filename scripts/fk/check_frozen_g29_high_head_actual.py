#!/usr/bin/env python3
"""Compose the grade-29 formal head with its actual active Clifford operators."""
import argparse
from collections import defaultdict
from ctypes import CDLL,c_void_p,c_long,c_ulong
from functools import lru_cache
from itertools import product
import hashlib
import json
from pathlib import Path

import numpy as np

from check_frozen_g29_high_head import bank,matrices
from check_frozen_null_socle_source_preimage import PLAN_SHA,templates
from solve_descendant_reduced_null_module import derivative,mul
from verify_descendant_prolongation_certificate import sha
from verify_frozen_null_next_frame_fock import BUCKETS,OFFSET

PRIMES=(65537,131071)
PHASE=((1,0),(0,1),(-1,0),(0,-1))


def wrapper(lib):
    rk=lib.frozen_socle_rank
    rk.argtypes=[c_void_p,c_long,c_long,c_ulong];rk.restype=c_long
    ns=lib.frozen_socle_left_nullspace
    ns.argtypes=[c_void_p,c_long,c_long,c_ulong,c_void_p,c_long];ns.restype=c_long
    return rk,ns


@lru_cache(None)
def translate(d,j,t,t0):
    """q_d^t q_0^t on a dual Fock row, including an exact Gaussian rephase."""
    i=j^(1<<(d//2))
    ii,z=derivative(d,i)
    assert ii==j
    k=i^1
    ii,v=derivative(0,k)
    assert ii==i
    u=mul(mul(z,v),PHASE[((t&1)-(t0&1))%4])
    assert u[1]==0 and abs(u[0])==1
    return k,u[0]


def left_bases(tags,Ts,Y,rk,ns,p):
    out={}
    dims={}
    counts=[]
    for t,rows,cols,m in matrices(tags,Ts,Y):
        r,c=m.shape
        rank=rk(m.ctypes.data,r,c,p)
        N=np.empty((r-rank,r),dtype=np.uint64)
        a=ns(m.ctypes.data,r,c,p,N.ctypes.data,len(N))
        assert a==len(N)
        hot=np.count_nonzero(N,axis=0)==1
        if a:
            assert np.all(np.count_nonzero(N[:,hot]==1,axis=1)>0)
            assert int(np.max(np.abs(m)))*max(1,r)*(p-1)<2**63
            assert not ((N.astype(np.int64)@m.astype(np.int64))%p).any()
        for j,k in enumerate(rows):
            assert k not in out
            out[k]=(t,N[:,j].astype(np.int32))
        dims[t]=a
        counts.append((t,rank,r,a))
    return out,dims,counts


def certify_sector(L,dims,Y,rk,b,e,p):
    start={t:sum(dims[u]*16 for u in sorted(dims) if u<t) for t in dims}
    ncols=sum(dims.values())*16
    if not ncols:
        return {'sector':[b,e],'rank':0,'cols':0}
    lower=0
    retained=None
    for ds in ((1,2,8),(1,2,3,4,6,8),(1,2,3,4,5,6,7,8,9,10,11,12,13,14,15)):
        m=np.zeros((len(ds)*len(Y)*16,ncols),dtype=np.int32)
        row=0
        for d in ds:
            for k in sorted(Y):
                t,v=L[((1,)+k,d)]
                t0,u=L[((1,)+k,0)]
                assert t^t0==d
                for j0 in BUCKETS[b^(t>>1),e]:
                    j=int(j0)
                    j2,z=translate(d,j,t,t0)
                    assert j2 in BUCKETS[b^(t0>>1),e]
                    at=start[t]+int(OFFSET[j])
                    a0=start[t0]+int(OFFSET[j2])
                    m[row,at:at+16*len(v):16]+=v
                    m[row,a0:a0+16*len(u):16]-=z*u
                    row+=1
        assert row==len(m)
        # Remove literal zero rows and exact duplicate signed rows.
        m=np.ascontiguousarray(m[np.any(m!=0,axis=1)])
        q=rk(m.ctypes.data,*m.shape,p)
        assert q>=lower
        lower=q
        retained=(ds,m)
        if q==ncols:
            break
    ds,m=retained
    return {'sector':[b,e],'rank':lower,'cols':ncols,'checked_rows':m.shape[0],
            'compared_active_derivatives':ds,
            'sha256_signed_modular_operand_rows':hashlib.sha256(m.astype('<i4').tobytes()).hexdigest()}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("results","library","output"):
        p.add_argument(k,type=Path)
    p.add_argument('--first-prime-only',action='store_true')
    a=p.parse_args()
    mt=a.results/"physical-fk-pure-primitive-source-20261119"
    files={'clifford':mt/'null-clifford-section-complete-fixture.json',
           'metric':mt/'null-metric-clifford-fixture.json','A3_plan':mt/'strict-A3-formal-plan.bin'}
    cl,metric=(json.loads(files[k].read_bytes()) for k in ('clifford','metric'))
    wire=files['A3_plan'].read_bytes();assert sha(files['A3_plan'])==PLAN_SHA
    tags,_,_,A=templates(cl,metric,wire,3,active_only=False)
    Ts,Y=bank(A,cl)
    assert len(Ts)==84 and len(Y)==144
    rk,ns=wrapper(CDLL(str(a.library)))
    proofs=[]
    for p in (PRIMES[:1] if a.first_prime_only else PRIMES):
        L,dims,counts=left_bases(tags,Ts,Y,rk,ns,p)
        assert sum(dims.values())==94
        report=[]
        for b,e in product(range(8),range(2)):
            result=certify_sector(L,dims,Y,rk,b,e,p)
            print(p,b,e,result['rank'],result['cols'],flush=True)
            report.append(result)
        loss=sum(q['cols']-q['rank'] for q in report)
        proofs.append({"prime":p,"formal_cokernel_dimensions_by_tag":dict(dims),
                       "formal_rank_checks":counts,"actual_dual_blocks":report,
                       "actual_high_frame_coupled_matter_rank":228*256-loss})
        out={"schema":"11d-frozen-g29-actual-high-frame-matter-rank-v1",
             'inputs':{k:sha(v) for k,v in files.items()},
             'matter_codomain_dimension':228*256,'proofs':proofs,
             'scope':'Rank below the row maximum is a lower bound unless independently lifted.'}
        a.output.write_text(json.dumps(out,indent=2)+'\n')
        print(p,'loss',loss,'rank',228*256-loss,flush=True)


if __name__=='__main__':
    main()
