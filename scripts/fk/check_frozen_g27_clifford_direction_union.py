#!/usr/bin/env python3
"""Exact modular lower bound: span the isolated active derivative families."""
import argparse
from collections import defaultdict
from ctypes import CDLL,c_void_p,c_long,c_ulong
import hashlib
import json
from pathlib import Path

import numpy as np

from check_frozen_g27_closed_matter_selected import prepare
from check_frozen_g29_high_head import bank
from check_frozen_null_socle_source_preimage import PLAN_SHA,templates
from verify_descendant_prolongation_certificate import sha


def bind(lib):
    rank=lib.frozen_socle_rank
    rank.argtypes=[c_void_p,c_long,c_long,c_ulong];rank.restype=c_long
    left=lib.frozen_socle_left_nullspace
    left.argtypes=[c_void_p,c_long,c_long,c_ulong,c_void_p,c_long];left.restype=c_long
    return rank,left


def coker(m,p,rk,ns):
    r,c=m.shape
    rank=rk(m.ctypes.data,r,c,p)
    N=np.empty((r-rank,r),dtype=np.uint64)
    actual=ns(m.ctypes.data,r,c,p,N.ctypes.data,len(N))
    assert actual==len(N)
    if len(N):
        s=N.astype(np.int64)
        limit=int(np.max(np.abs(m)))*r*(p-1) if m.size else 0
        assert limit<2**63
        if m.size and np.count_nonzero(m)*8 < m.size:
            # Sparse exact replay of each nonempty column, in bounded slabs.
            col,row=np.nonzero(m.T)
            counts=np.bincount(col,minlength=c)
            starts=np.r_[0,np.cumsum(counts[counts>0])]
            for i in range(0,len(starts)-1,128):
                sl=starts[i:min(i+128,len(starts)-1)+1]
                idx=slice(sl[0],sl[-1])
                coeff=m[row[idx],col[idx]].astype(np.int64)
                v=s[:,row[idx]]*coeff
                assert not (np.add.reduceat(v,sl[:-1]-sl[0],axis=1)%p).any()
        else:
            assert not ((s@m)%p).any()
    return N.astype(np.int32),rank


def upper_on_projection(T,Y,tags,chosen,lib,pr):
    rk,ns=bind(lib)
    rows_T=1488
    L={}
    geo={}
    dims={}
    ifirst=[]
    for t,rows,m in prepare(T,Y,tags,chosen):
        N,q=coker(m,pr,rk,ns)
        r,c=m.shape
        dims[t]=len(N)
        for i,(kind,cap,d,a) in enumerate(rows):
            if kind:
                p=(cap,a)
                assert p not in geo or geo[p]==(t^d)
                geo[p]=t^d
                assert (p,d) not in L
                L[p,d]=N[:,i]
        ifirst.append({"sector":t,"rows":r,"cols":c,"modular_formal_rank":q,
                       "left_kernel_dimension":len(N)})
    assert len(geo)==144*len(chosen)
    assert len(L)==len(geo)*16, "unexpected absent formal coordinate"
    results=[]
    for u in range(16):
        # The d-only family V_d is the orthogonal to the restriction of
        # ker(A^T) on the corresponding formal target slice. This is the
        # exact row condition for an output with T=b=0 and every other
        # selected active derivative slot zero.
        gs=sorted(p for p,t in geo.items() if t==u)
        vectors=[]
        sources=[]
        for d in range(16):
            I=np.ascontiguousarray(np.stack([L[g,d] for g in gs],axis=0))
            assert I.shape==(len(gs),dims[u^d])
            B,q=coker(I,pr,rk,ns)
            vectors.append(B)
            sources.append({'active_d':d,'cokernel_restriction_rank':q,
                            'isolated_family_dimension':len(B)})
        W=np.ascontiguousarray(np.concatenate(vectors,axis=0))
        move=rk(W.ctypes.data,*W.shape,pr)
        results.append({'sector':u,'selected_U_geometry_rows':len(gs),'image_span_rank':move,
                        'isolated_families':sources,
                        'span_source_rows_sha256':hashlib.sha256(W.astype('<i4').tobytes()).hexdigest()})
    return {'prime':pr,'module_span_dimension_per_active_coefficient':sum(x['image_span_rank'] for x in results),
            'formal_blocks':ifirst,'pure_derivative_spans':results}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('results','library','output'):
        p.add_argument(k,type=Path)
    p.add_argument('--missing',type=int,nargs='+',required=True)
    a=p.parse_args()
    assert len(set(a.missing))==len(a.missing) and all(0<=k<16 for k in a.missing)
    mt=a.results/'physical-fk-pure-primitive-source-20261119'
    files={'clifford':mt/'null-clifford-section-complete-fixture.json',
           'metric':mt/'null-metric-clifford-fixture.json','A3_plan':mt/'strict-A3-formal-plan.bin'}
    cl,metric=(json.loads(files[k].read_bytes()) for k in ('clifford','metric'))
    wire=files['A3_plan'].read_bytes();assert sha(files['A3_plan'])==PLAN_SHA
    tags,_,_,A=templates(cl,metric,wire,3,active_only=False)
    T,Y=bank(A,cl,include_b=True,add_b_to_rarita=False)
    lib=CDLL(str(a.library))
    receipts=[]
    for prime in (65537,131071):
        x=upper_on_projection(T,Y,tags,a.missing,lib,prime)
        receipts.append(x)
        print(prime,x['module_span_dimension_per_active_coefficient'],flush=True)
    r=max(x['module_span_dimension_per_active_coefficient'] for x in receipts)
    output={"schema":"11d-frozen-grade27-common-Clifford-direction-span-lower-v1",
            "input_sha256":{k:sha(v) for k,v in files.items()},
            "selected_missing_labels":a.missing,
            "additional_actual_matter_rank_lower_bound":256*r,
            "dimension_per_active_coefficient":r,
            "proofs":receipts,
            "scope":"Selected U projection at zero T,b and zero metric curvature on high frame. Lower only."}
    a.output.write_text(json.dumps(output,indent=2)+'\n')


if __name__=='__main__':
    main()
