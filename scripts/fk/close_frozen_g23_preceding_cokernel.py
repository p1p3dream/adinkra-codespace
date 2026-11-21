#!/usr/bin/env python3
"""Close the one formal grade-23 head deficit by the actual lower-frame response."""
import argparse
from collections import defaultdict
from ctypes import CDLL,c_void_p,c_long,c_ulong
import hashlib
from itertools import combinations
import json
from pathlib import Path
import struct

import numpy as np

from check_frozen_flat_a3_injectivity import accum,axpy
from check_frozen_g27_matter_radical_packets import prepare_banks,radical_A3,row_tag,xor_bits
from check_frozen_g27_metric_triangular import tag_combinations
from check_frozen_g27_radical_matter_deficit_fill import two_radical_A3
from check_frozen_g29_metric_triangular import metric_head
from check_frozen_null_socle_source_preimage import PLAN_SHA,get_chart
from check_frozen_null_source_high_grades import FORMS,TRANS,metric_weights,exact_weighted_support
from probe_frozen_null_next_frame_hook import exact_raw_metric_columns
from run_g27_cartan_stonkbot import publish
from verify_descendant_prolongation_certificate import sha


def read_sparse(path):
    raw=path.read_bytes()
    magic,count=struct.unpack_from('<8sQ',raw)
    assert magic==b'FKRCOO01'
    v=np.frombuffer(raw,dtype='<u8',offset=16)
    assert len(v)==count
    return (v>>16).astype(np.int64),(v&65535).astype(np.int64)


def formal_projection(A,piv,m,n,prime,ns):
    ix,vals=A
    rows=ix%m
    cols=ix//m
    selected=np.full(n,-1,dtype=np.int32)
    selected[np.asarray(piv,dtype=np.int32)]=np.arange(len(piv))
    take=selected[cols]>=0
    d=np.zeros((m,len(piv)),dtype=np.int32)
    d[rows[take],selected[cols[take]]]=vals[take]
    assert len(piv)==m-1
    L=np.empty(m,dtype=np.uint64)
    assert ns(d.ctypes.data,*d.shape,prime,L.ctypes.data,1)==1
    start=np.r_[0,1+np.flatnonzero(np.diff(cols))]
    assert m*(prime-1)**2<2**63
    assert not (np.add.reduceat(L[rows].astype(np.int64)*vals,start)%prime).any()
    assert L.any()
    return L


def main():
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('results','flint','sparse','pivots','output'):a.add_argument(k,type=Path)
    z=a.parse_args()
    root=z.results/'physical-fk-pure-primitive-source-20261119'
    dd=z.results/'physical-dual-typed-first-local-gauge-20261119'
    fs={'clifford':root/'null-clifford-section-complete-fixture.json',
        'metric':root/'null-metric-clifford-fixture.json','A3_plan':root/'strict-A3-formal-plan.bin',
        'preceding':dd/'frozen-null-g23-preceding-sparse-GPU.json',
        'sparse_matrix':z.sparse,'GPU_pivot_columns':z.pivots}
    cl,metric,preceding=(json.loads(fs[k].read_bytes()) for k in ('clifford','metric','preceding'))
    wire=fs['A3_plan'].read_bytes();assert sha(fs['A3_plan'])==PLAN_SHA
    p=preceding['prime'];assert p==257
    missing,=[x for x in preceding['blocks'] if x['rank_lower_bound']<x['target_rows']]
    assert missing['doubled_weight']==[1,1,23,0] and missing['residue_matrix_sha256']==sha(z.sparse)
    mx,px=map(json.loads,z.pivots.read_bytes().splitlines())
    m,n=missing['projection_rows'],missing['source_columns']
    assert (mx['rows'],mx['columns'],mx['rank'],mx['prime'])==(m,n,m-1,p)
    assert len(px)==len(set(px))==m-1
    ns=CDLL(str(z.flint)).frozen_socle_left_nullspace
    ns.argtypes=[c_void_p,c_long,c_long,c_ulong,c_void_p,c_long];ns.restype=c_long
    rk=CDLL(str(z.flint)).frozen_socle_rank
    rk.argtypes=[c_void_p,c_long,c_long,c_ulong];rk.restype=c_long
    L=formal_projection(read_sparse(z.sparse),px,m,n,p,ns)
    print('one validated modular left annihilator',np.count_nonzero(L),'of',m,flush=True)

    index={tuple(x):j for j,x in enumerate(metric['h_component_labels'])}
    raw=list(exact_raw_metric_columns(cl,metric))
    hp=metric_head(cl,raw,1); hm=metric_head(cl,raw,-1)
    exact_weighted_support(metric_weights(hm,metric),0)
    K=get_chart(cl,1); J=get_chart(cl,-1)
    t1=[t&15 for t,_ in K]; tm=[t&15 for t,_ in J]
    geom=list(combinations(TRANS,2))
    keys=[(1<<i)|(1<<j) for i,j in geom]
    A=radical_A3(cl,wire,K)
    Cp=[axpy(dict(A[q|2]),A[q|1],-1) for q in keys]
    M=[{(j,w>>16):c for (j,w),c in hp[index[x]].items()} for x in FORMS]
    label=[]
    for k,rows,u in ((0,M,4),(1,Cp,2)):
        for j,v in enumerate(rows):
            tag=row_tag(v,t1)
            label.extend((k,j,mask) for mask,x in tag_combinations(u) if tag^x==1)
    assert len(label)==m
    lowtwo=two_radical_A3(cl,wire,J,(1,2))
    Ct=[axpy(dict(lowtwo.get(q|2,{})),lowtwo.get(q|1,{}),-1) for q in keys]
    top=[]
    for k,j,om in label:
        if not k:
            vec={(h,0,w.bit_length()-1):c for (h,w),c in hm[index[FORMS[j]]].items()}
            assert all(0<=d<16 for h,r,d in vec)
        else:
            vec=Ct[j]
        top.append(vec)
    U=defaultdict(dict)
    for coeff,(k,j,om),v in zip(L,label,top,strict=True):
        if not coeff:continue
        for (h,r,d),val in v.items():
            if r&om:continue
            s=sum(i-(om&((1<<i)-1)).bit_count() for i in range(16) if r>>i&1)
            accum(U[d],(h,r|om),int(coeff)*val*(-1)**s)
    u={d:{q:c%p for q,c in vec.items() if c%p} for d,vec in U.items() if vec}
    tags={}
    for d,v in u.items():
        if v:
            tags[d]=row_tag(v,tm)
    assert len(set(tags.values()))==len(tags)
    print('nonzero derivative slices of the lower-frame response:',len(tags),flush=True)
    V=[{(h,w>>16):c for (h,w),c in axpy(dict(hm[index[0,j]]),hm[index[1,j]],-1).items()}
       for j in TRANS]
    records=[]
    for t,nmetric,X,_,cols in prepare_banks(V,[],tm,4,1,3,with_keys=True):
        matches=[d for d,q in tags.items() if q==t]
        if not matches:continue
        d,=matches
        A=np.zeros((X.shape[0]+1,X.shape[1]),dtype=np.int32)
        A[:-1]=X
        ci={k:i for i,k in enumerate(cols)}
        for k,v in u[d].items():A[-1,ci[k]]=v
        rr=rk(A.ctypes.data,*A.shape,p)
        assert rr in (len(X),len(X)+1)
        records.append({'xor':t,'active_derivative':d,'metric_rows':len(X),'augmented_rank':rr,
                        'matrix_sha256':hashlib.sha256(memoryview(A)).hexdigest()})
        if rr==len(A):break
    won=bool(records and records[-1]['augmented_rank']==records[-1]['metric_rows']+1)
    oldlo=sum(q['rank_lower_bound'] for q in preceding['blocks'])
    cap=sum(q['target_rows'] for q in preceding['blocks'])
    newlo=(oldlo+int(won))*256
    out={'schema':'11d-frozen-grade23-preceding-cokernel-closure-v1','prime':p,
         'H1_head_modular_deficit':1,'exact_full_modular_left_basis_vector':[int(x) for x in L],
         'all_H1_head_column_residuals_verified':n,
         'lower_Hminus1_conditioned_active_probes':records,'head_surjective_via_one_invertible_active_derivative':won,
         'whole_metric_and_Cprime_rank_lower_bound':newlo,
         'whole_metric_and_Cprime_rank_upper_bound':cap*256,
         'rank_exact':won,'inputs':{k:sha(v) for k,v in fs.items()},
         'scope':'Literal ordinary metric and top C-prime of frozen grade 23 at nonzero null momentum, on one minimal active Clifford column. Other matter packets not covered.'}
    publish(z.output,out)
    print('grade23 preceding',newlo,'of',cap*256,flush=True)


if __name__=='__main__':
    main()
