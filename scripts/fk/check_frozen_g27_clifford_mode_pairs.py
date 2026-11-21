#!/usr/bin/env python3
"""A common-active-state grade-27 lower bound from paired Clifford modes."""
import argparse
from ctypes import CDLL
import hashlib
import json
from pathlib import Path

import numpy as np

from check_frozen_g27_clifford_direction_union import bind,coker
from check_frozen_g27_closed_matter_selected import prepare
from check_frozen_g29_high_head import bank
from check_frozen_null_socle_source_preimage import PLAN_SHA,templates
from solve_descendant_reduced_null_module import derivative
from verify_descendant_prolongation_certificate import sha


def actual_pairs(T,Y,tags,chosen,lib,p):
    rk,ns=bind(lib)
    geo,L,dims={}, {},{}
    form=[]
    for t,rows,a in prepare(T,Y,tags,chosen):
        N,r=coker(a,p,rk,ns)
        dims[t]=len(N)
        for k,(kind,cap,d,miss) in enumerate(rows):
            if kind:
                g=(cap,miss)
                assert g not in geo or geo[g]==(t^d)
                geo[g]=t^d
                L[(g,d)]=N[:,k].copy()
        form.append({'sector':t,'formal_rows':a.shape[0],'formal_cols':a.shape[1],
                     'formal_rank':r,'checked_left_kernel_size':len(N)})
    assert len(geo)==144*len(chosen)
    assert len(L)==len(geo)*16
    # Directly check the one-bit common destination and Jordan-Wigner ratio.
    for m in range(256):
        for j in range(8):
            i,a=derivative(2*j,m)
            k,b=derivative(2*j+1,m)
            assert i==k==m^(1<<j) and a[1]==b[0]==0
            assert b[1]==(1 if m>>j&1 else -1)*a[0]
    spectra=[]
    for u in range(8):
        gs=sorted(g for g,t in geo.items() if t>>1==u)
        low=np.array([geo[g]&1 for g in gs],dtype=np.int32)
        families=[]
        table=[]
        for j in range(8):
            V=[]
            counts=[]
            for t0 in (0,1):
                t=2*(u^j)+t0
                ds=[geo[g]^t for g in gs]
                assert all(d in (2*j,2*j+1) for d in ds)
                D=np.ascontiguousarray(np.stack([L[g,d] for g,d in zip(gs,ds,strict=True)]))
                assert D.shape==(len(gs),dims[t])
                N,r=coker(D,p,rk,ns)
                # At output bit j=1: i^(geometry_low - formal_low)
                # times the actual odd derivative adds -1 only when
                # its formal-low tag is zero. Even derivatives are real.
                phase=np.array([(-1 if d&1 and not t0 else 1) for d in ds],dtype=np.int32)
                V.append(N*phase[None,:])
                counts.append(len(N))
            A=np.ascontiguousarray(np.concatenate(V,axis=0))
            B=A*np.where(low,-1,1).astype(np.int32)[None,:]
            # At output bit j=0 the low-1 geometry block changes sign.
            # The alternative effect on formal-low 1 is an immaterial
            # common sign on that entire set of input columns.
            families.append((B,A))
            table.append({"mode":j,"left_restriction_nullities":counts,
                          "basis_positive_sha256":hashlib.sha256(A.astype('<i4').tobytes()).hexdigest()})
        cache={}
        result=[]
        for m in range(256):
            selected=tuple(int(bool(m>>j&1)) if np.any(a!=b) else 0
                           for j,(a,b) in enumerate(families))
            if selected not in cache:
                W=np.ascontiguousarray(np.concatenate([families[j][v] for j,v in enumerate(selected)]))
                cache[selected]=rk(W.ctypes.data,*W.shape,p) if len(W) else 0
            result.append(cache[selected])
        spectra.append({"spin_xor_high":u,"geometry_rows":len(gs),"actual_rank_per_Fock_output":result,
                        "independent_rank_sum":sum(result),"paired_family_counts":table})
    return {"prime":p,"actual_lower_bound":sum(x['independent_rank_sum'] for x in spectra),
            "formal_banks":form,"Fock_spectra":spectra}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("results","library","output"):
        p.add_argument(k,type=Path)
    p.add_argument('--missing',nargs='+',type=int,required=True)
    p.add_argument('--first-prime-only',action='store_true')
    a=p.parse_args()
    mt=a.results/'physical-fk-pure-primitive-source-20261119'
    files={'clifford':mt/'null-clifford-section-complete-fixture.json',
           'metric':mt/'null-metric-clifford-fixture.json','A3_plan':mt/'strict-A3-formal-plan.bin'}
    cl,metric=(json.loads(files[k].read_bytes()) for k in ('clifford','metric'))
    wire=files['A3_plan'].read_bytes();assert sha(files['A3_plan'])==PLAN_SHA
    tags,_,_,A=templates(cl,metric,wire,3,active_only=False)
    T,Y=bank(A,cl,include_b=True,add_b_to_rarita=False)
    lib=CDLL(str(a.library))
    data=[]
    for prime in ((65537,) if a.first_prime_only else (65537,131071)):
        x=actual_pairs(T,Y,tags,a.missing,lib,prime)
        data.append(x)
        print(prime,"pair lower",x['actual_lower_bound'],flush=True)
        out={'schema':'11d-frozen-grade27-paired-active-Clifford-lower-v1',
             'inputs':{k:sha(v) for k,v in files.items()},
             'tested_missing_radical_labels':a.missing,
             'actual_U_rank_lower_bound':max(v['actual_lower_bound'] for v in data),
             'proofs':data,
             'scope':'Selected U rows of the high frame at T=b=0; distinct active output states checked independently.'}
        a.output.write_text(json.dumps(out,indent=2)+'\n')


if __name__=='__main__':
    main()
