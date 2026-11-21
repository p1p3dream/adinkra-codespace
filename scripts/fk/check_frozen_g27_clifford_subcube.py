#!/usr/bin/env python3
"""Whole-U conditional rank bound using actual Clifford subcubes."""
import argparse
from ctypes import CDLL
from functools import reduce
import hashlib
from itertools import combinations,product
import json
from operator import xor
from pathlib import Path

import numpy as np

from check_frozen_g27_clifford_direction_union import bind,coker
from check_frozen_g27_closed_matter_selected import prepare
from check_frozen_g29_high_head import bank
from check_frozen_null_socle_source_preimage import PLAN_SHA,templates
from solve_descendant_reduced_null_module import derivative,mul
from verify_descendant_prolongation_certificate import sha

I=((1,0),(0,1),(-1,0),(0,-1))


def fock_tag(m):
    return reduce(xor,(j for j in range(8) if m>>j&1),0)


def cube(modes):
    levels=[]
    for k in range(len(modes)+1):
        for slots in combinations(modes,k):
            levels.append(sum(1<<j for j in slots))
    return sorted(levels)


def verify_equivalence(states,modes):
    # Every translate by a fixed outside occupation pattern is equivalent
    # by diagonal signs. Test also the odd Clifford generators.
    outside=[j for j in range(8) if j not in modes]
    for c in cube(outside):
        for m in states:
            for j in modes:
                for d in (2*j,2*j+1):
                    i,x=derivative(d,m)
                    k,y=derivative(d,m|c)
                    assert k==i|c and i==m^(1<<j)
                    sign=(-1)**((c&((1<<j)-1)).bit_count())
                    assert y==(sign*x[0],sign*x[1])


def preprocess(T,Y,tags,chosen,lib,p):
    rk,ns=bind(lib)
    L,geo,dims={}, {},{}
    formal=[]
    for t,rows,m in prepare(T,Y,tags,chosen):
        H,r=coker(m,p,rk,ns)
        dims[t]=len(H)
        for i,(kind,cap,d,a) in enumerate(rows):
            if kind:
                g=(cap,a)
                assert g not in geo or geo[g]==t^d
                geo[g]=t^d
                L[g,d]=H[:,i].copy()
        formal.append({"tag":t,"rank":r,"rows":m.shape[0],"cols":m.shape[1],"left_kernel_size":len(H)})
    assert len(geo)==len(chosen)*144 and len(L)==16*len(geo)
    groups={u:sorted(g for g,t in geo.items() if t==u) for u in range(16)}
    Q={}
    pure={}
    for g,gs in groups.items():
        V=[]
        for d in range(16):
            D=np.ascontiguousarray(np.stack([L[a,d] for a in gs]))
            assert D.shape==(len(gs),dims[g^d])
            Z,_=coker(D,p,rk,ns)
            V.append(Z)
        S=np.ascontiguousarray(np.concatenate(V,axis=0))
        Q[g],pure[g]=coker(np.ascontiguousarray(S.T),p,rk,ns)
        assert Q[g].shape==(len(gs)-pure[g],len(gs))
    return groups,dims,L,Q,pure,formal


def calculate(modes,groups,dims,L,Q,pure,lib,p):
    rk,ns=bind(lib)
    derivs=[d for j in modes for d in (2*j,2*j+1)]
    states=cube(modes)
    verify_equivalence(states,modes)
    block={}
    kernel_sizes={}
    for t in range(16):
        z=[np.stack([L[c,d] for c in groups[t^d]],axis=0) for d in derivs]
        D=np.ascontiguousarray(np.concatenate(z,axis=0))
        assert D.shape[1]==dims[t]
        N,r=coker(D,p,rk,ns)
        kernel_sizes[t]=len(N)
        st=0
        for d in derivs:
            g=t^d
            ed=st+len(groups[g])
            # Geometric quotient after ignoring contributions that are
            # independently covered by single-generator mode families.
            a=Q[g].astype(np.int64)
            assert a.shape[1]*(p-1)**2<2**63
            block[t,d]=((a@N[:,st:ed].astype(np.int64).T)%p).astype(np.int32)
            st=ed
        assert st==D.shape[0]
    records=[]
    for k,e in product(range(8),range(2)):
        # Row parity is flipped by each tested q_d.
        pos={}
        r=0
        for m in states:
            for g in range(16):
                if m.bit_count()%2==1-e and (fock_tag(m)^(g>>1))==k:
                    pos[g,m]=r
                    r+=len(Q[g])
        src=[]
        c=0
        for s in states:
            for t in range(16):
                if s.bit_count()%2==e and (fock_tag(s)^(t>>1))==k:
                    src.append((s,t,c))
                    c+=kernel_sizes[t]
        A=np.zeros((r,c),dtype=np.int32)
        for s,t,c0 in src:
            for d in derivs:
                g=t^d
                m=s^(1<<(d//2))
                r0=pos[g,m]
                s2,a=derivative(d,m)
                assert s2==s
                re,im=mul(a,I[((g&1)-(t&1))%4])
                assert im==0 and abs(re)==1
                B=block[t,d]
                assert B.shape==(len(Q[g]),kernel_sizes[t])
                A[r0:r0+B.shape[0],c0:c0+B.shape[1]]+=re*B
        q=rk(A.ctypes.data,r,c,p) if r and c else 0
        records.append({"sector":k,"parity":e,"quotient_rows":r,"columns":c,
                        "rank":q,"operand_sha256_int32":hashlib.sha256(A.astype('<i4').tobytes()).hexdigest()})
    gain=sum(r['rank'] for r in records)
    return {"modes":modes,"active_cube_states":len(states),
            "complement_pattern_copies":256//len(states),
            "pure_rank_per_active_state":sum(pure.values()),
            "formal_kernel_sizes":kernel_sizes,
            "verified_cube_quotient_rank":gain,
            "actual_U_lower_bound":sum(pure.values())*256+gain*(256//len(states)),
            "Fock_sector_ranks":records}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('results','library','output'):
        p.add_argument(k,type=Path)
    p.add_argument('--modes',nargs='+',type=int,required=True)
    p.add_argument('--missing',type=int,nargs='*',default=list(range(16)))
    p.add_argument('--first-prime-only',action='store_true')
    a=p.parse_args()
    assert len(set(a.modes))==len(a.modes) and all(0<=i<8 for i in a.modes)
    assert len(set(a.missing))==len(a.missing) and all(0<=i<16 for i in a.missing)
    mt=a.results/'physical-fk-pure-primitive-source-20261119'
    files={'clifford':mt/'null-clifford-section-complete-fixture.json',
           'metric':mt/'null-metric-clifford-fixture.json','A3_plan':mt/'strict-A3-formal-plan.bin'}
    cl,metric=(json.loads(files[k].read_bytes()) for k in ('clifford','metric'))
    wire=files['A3_plan'].read_bytes();assert sha(files['A3_plan'])==PLAN_SHA
    tags,_,_,A=templates(cl,metric,wire,3,active_only=False)
    T,Y=bank(A,cl,include_b=True,add_b_to_rarita=False)
    lib=CDLL(str(a.library))
    data=[]
    for z in ((65537,) if a.first_prime_only else (65537,131071)):
        groups,dims,L,Q,pure,formal=preprocess(T,Y,tags,a.missing,lib,z)
        print(z,'pure',sum(pure.values()),flush=True)
        x=calculate(a.modes,groups,dims,L,Q,pure,lib,z)
        x.update({'prime':z,'formal':formal})
        print(z,'cube gain',x['verified_cube_quotient_rank'],'actual bound',x['actual_U_lower_bound'],flush=True)
        data.append(x)
        obj={'schema':'11d-frozen-grade27-conditioned-subcube-rank-lower-v1',
             'inputs':{k:sha(v) for k,v in files.items()},'selected_omitted_labels':a.missing,
             'additional_actual_U_rank_lower_bound':max(x['actual_U_lower_bound'] for x in data),'proofs':data,
             'scope':'High-frame actual U at fixed preceding curvature packets, modular lower bound.'}
        a.output.write_text(json.dumps(obj,indent=2)+'\n')


if __name__=='__main__':
    main()
