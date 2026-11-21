#!/usr/bin/env python3
"""Build the grade-25 T,b cokernel lift on all formal active derivative labels."""
import argparse
from collections import defaultdict
from ctypes import CDLL,c_int,c_long,c_uint32,c_ulong,c_void_p
import hashlib
from itertools import combinations
import json
from math import lcm
from pathlib import Path

import numpy as np

from check_frozen_flat_a3_injectivity import axpy
from check_frozen_g27_matter_radical_packets import prepare_banks,radical_A3,row_tag,xor_bits
from check_frozen_g27_radical_matter_deficit_fill import two_radical_A3
from check_frozen_g29_metric_triangular import metric_head
from check_frozen_null_socle_source_preimage import PLAN_SHA,get_chart
from check_frozen_null_source_high_grades import FORMS,TRANS
from lift_frozen_flat_a3_radical_rank import lift
from probe_frozen_null_next_frame_hook import exact_raw_metric_columns
from run_g27_cartan_stonkbot import publish
from verify_descendant_prolongation_certificate import sha


def sha_arr(A):
    return hashlib.sha256(memoryview(A)).hexdigest()


def bind(path):
    L=CDLL(str(path))
    ns=L.frozen_socle_left_nullspace
    ns.argtypes=[c_void_p,c_long,c_long,c_ulong,c_void_p,c_long];ns.restype=c_long
    return ns


def rational_lift(A,B,P):
    basis=[]
    mx=dn=0
    for b in B:
        parts=[lift(int(v),P) for v in b]
        den=lcm(*(d for _,d in parts))
        coeff=[n*(den//d) for n,d in parts]
        assert all((x*den-v)%P==0 for x,v in zip(map(int,b),coeff,strict=True))
        mx=max(mx,max(abs(x) for x in coeff));dn=max(dn,den)
        basis.append(coeff)
    assert mx*int(np.max(np.abs(A)))*int(np.count_nonzero(A,axis=0).max())<2**63
    ns=np.array(basis,dtype=np.int64)
    rr,cc=np.nonzero(A.T)
    ww=A[cc,rr].astype(np.int64)
    bounds=np.r_[0,np.cumsum(np.bincount(rr,minlength=A.shape[1]))]
    pos=bounds[:-1][np.diff(bounds)>0]
    for i in range(0,len(B),32):
        chunk=(ns[i:i+32,cc]*ww).T
        assert not np.add.reduceat(chunk,pos,axis=0).any()
    return {'maximum_lift_denominator':dn,'maximum_lift_numerator':mx,
            'integer_basis_sha256':sha_arr(ns)}


def left_bank(A,chart,ns,p,exact,wanted):
    K=sorted(A)
    assert len(K)==93
    high={}; proof=[]
    for u,nlow,mat,rows,cols in prepare_banks([], [A[m] for m in K],
                         [x&15 for x,_ in chart],5,1,3,with_keys=True):
        target=mat.shape[0]
        L=np.empty((target-wanted[u],target),dtype=np.uint64)
        got=ns(mat.ctypes.data,*mat.shape,p,L.ctypes.data,len(L))
        assert got==len(L),(u,got,len(L))
        assert np.all(np.count_nonzero(L[:,(np.count_nonzero(L,axis=0)==1)]==1,axis=1)>0)
        matred=mat.astype(np.int64)%p
        assert int(np.max(matred))*(p-1)*mat.shape[0]<2**63
        assert not ((L.astype(np.int64)@matred)%p).any()
        Z={}
        for r,l in enumerate(L):
            Z[r]=[(j,m,int(l[i])) for i,(_,j,m) in enumerate(rows) if l[i]]
        high[u]=Z
        stat={'xor':u,'rows':target,'cols':mat.shape[1],'lifted_modular_defect':got,
              'left_basis_u64_sha256':sha_arr(L),'literal_bank_sha256':sha_arr(mat),
              'modular_residuals_checked':got*mat.shape[1]}
        if exact:
            for pp in (2147483647,2305843009213693951):
                B=np.empty_like(L)
                b=ns(mat.ctypes.data,*mat.shape,pp,B.ctypes.data,len(B))
                assert b==len(B),(u,b,len(B))
                try:
                    stat.update(rational_lift(mat,B,pp))
                except ValueError:
                    continue
                stat['rational_lift_prime']=pp
                break
        proof.append(stat)
        print('H3 cokernel',u,target,got,'integer_lift',bool(stat.get('integer_basis_sha256')),flush=True)
    return K,high,proof


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('results','flint','native','stage','manifest'):
        p.add_argument(name,type=Path)
    p.add_argument('--prime',type=int,choices=(257,509),default=257)
    p.add_argument('--lift-high',action='store_true')
    p.add_argument('--count',type=int,default=16)
    a=p.parse_args()
    mt=a.results/'physical-fk-pure-primitive-source-20261119'
    d=a.results/'physical-dual-typed-first-local-gauge-20261119'
    files={'clifford':mt/'null-clifford-section-complete-fixture.json',
           'metric':mt/'null-metric-clifford-fixture.json','A3_plan':mt/'strict-A3-formal-plan.bin',
           'high_gpu':d/'frozen-null-g25-high-Tb-GPU-ranks.json'}
    cl,metric,ref=(json.loads(files[k].read_bytes()) for k in ('clifford','metric','high_gpu'))
    plan=files['A3_plan'].read_bytes();assert sha(files['A3_plan'])==PLAN_SHA
    H3=get_chart(cl,3);H1=get_chart(cl,1)
    tags=[t&15 for t,_ in H1]
    t3=[t&15 for t,_ in H3]
    A3=radical_A3(cl,plan,H3)
    want={b['doubled_weight'][1]:b['rank_lower_bound'] for b in ref['blocks']}
    assert len(want)==16 and sum(want.values())==8840
    K,L,cert=left_bank(A3,H3,bind(a.flint),a.prime,a.lift_high,want)
    assert sum(map(len,L.values()))==2320
    ix={tuple(x):j for j,x in enumerate(metric['h_component_labels'])}
    h1=metric_head(cl,list(exact_raw_metric_columns(cl,metric)),1)
    Ms=[{(h,q>>16):v for (h,q),v in h1[ix[x]].items() if q>>16} for x in FORMS]
    A1=radical_A3(cl,plan,H1)
    N=[axpy(dict(A1[((1<<j)|(1<<k)|2)]),A1[((1<<j)|(1<<k)|1)],-1)
       for j,k in combinations(TRANS,2)]
    B=two_radical_A3(cl,plan,H1)
    formtags={m:row_tag(A3[m],t3) for m in K}
    by=defaultdict(list)
    offsets=set()
    for i,m in enumerate(K):
        for (h,r,q),v in B.get(m,{}).items():
            assert r.bit_count()==2
            offsets.add(tags[h]^xor_bits(r)^q^formtags[m])
            if v%a.prime:by[i,q].append((h,r,q,v%a.prime))
    offset,=offsets
    A=[];ao=[0]
    for i in range(93):
        for d in range(16):
            A.extend(by[i,d])
            ao.append(len(A))
    A=np.asarray(A,dtype=np.int32)
    ao=np.asarray(ao,dtype=np.uint32)
    native=CDLL(str(a.native)).frozen_g25_matter_defect_scatter
    native.argtypes=[c_uint32]*4+[c_void_p]*7; native.restype=c_int
    a.stage.mkdir(parents=True,exist_ok=True)
    records=[]
    for t,nh,head,_,cols in prepare_banks(Ms,N,tags,4,1,3,with_keys=True):
        if len(records)>=a.count:break
        off=[0]; terms=[]; ds=[]
        for d in range(16):
            u=t^d^offset
            for l in L[u].values():
                terms.extend(l);off.append(len(terms));ds.append(d)
        assert len(ds)==2320
        lo=np.asarray(off,dtype=np.uint32); ell=np.asarray(terms,dtype=np.int32)
        active=np.asarray(ds,dtype=np.uint8)
        Col=np.full((144,65536),-1,dtype=np.int32)
        for j,(h,r) in enumerate(cols):Col[h,r]=j
        out=np.zeros((len(head)+len(ds),len(cols)),dtype='<u2')
        out[:len(head)]=head%a.prime
        rc=native(a.prime,len(cols),len(out),len(head),*(q.ctypes.data for q in (lo,ell,active,ao,A,Col,out)))
        assert not rc,(t,rc)
        w=(25,t,3,1)
        np.save(a.stage/('w-'+'_'.join(map(str,w))+'.npy'),out,allow_pickle=False)
        rec={'doubled_weight':w,'orbit':1,'projection_rows':len(out),'source_columns':len(cols),
             'target_rows':len(out),'rank_lower_bound':None,'head_rows':len(head),
             'head_metric_only_rows':nh,'formal_defect_rows':len(ds),'residue_dtype':'uint16',
             'residue_matrix_sha256':sha_arr(out)}
        records.append(rec)
        publish(a.manifest,{'schema':'11d-frozen-grade25-formal-Tb-completion-v1','prime':a.prime,
              'inputs':{k:sha(x) for k,x in files.items()},'literal_high_frame':cert,
              'independent_active_labels':16,'tag_offset':offset,'blocks':records})
        print('staged H1',t,out.shape,'sparse operands',len(ell),'x',len(A),flush=True)


if __name__=='__main__':
    main()
