#!/usr/bin/env python3
"""Check the exact 28-vector H0 frame against the literal matrix and GPU bytes."""
import argparse
from hashlib import sha256
import json
from math import gcd
from pathlib import Path

import numpy as np

from frozen_Maxwell_signed_limbs import encode_signed
from transport_frozen_Maxwell_receivers import digest


def run(raw, q, out):
    out.mkdir(parents=True,exist_ok=True)
    src=raw/'stage.json'
    meta=json.loads(src.read_text())['cases']['H0']
    op=raw/meta['compact_file']
    sel=q/'H0-projector-selected.json'
    selection=json.loads(sel.read_text())
    stages=q/'H0-projector-plans.json'
    J=json.loads(stages.read_text())
    assert selection['source']==digest(stages) and J['raw_stage_sha256']==digest(src)
    assert J['raw_operands_sha256']==meta['compact_file_sha256']==digest(op)
    assert selection['rank_lower_bound']==len(selection['selected'])==meta['expected_nullity']==28
    p=selection['prime']
    with np.load(op) as O:
        f=O['coordinate_basis'].astype(np.int64)
        ptr=O['indptr'].astype(np.int64)
        indices=O['indices']
        coef=O['coefficients'].astype(np.int64)
    m,n=meta['shape']
    assert len(f)==n and len(ptr)==n+1 and ptr[-1]==len(coef)
    col=np.repeat(np.arange(n,dtype=np.int64),np.diff(ptr))
    X=(f[:,0]<<9)|f[:,1]
    i=np.argsort(X)
    X=X[i]
    assert not np.any(f[:,2]) and np.all(X[1:]>X[:-1])
    norm=np.zeros(m,dtype=np.int64)
    np.add.at(norm,indices,np.abs(coef))
    rowbound=int(norm.max(initial=0))
    primes=(1073741783,1073741723,1073741719,1073741663,1073741567)
    from math import isqrt
    assert all(all(P%d for d in range(3,isqrt(P)+1,2)) for P in primes)
    kernel_ptr=[0]
    kernel_indices=[]
    kernel_values=[]
    details=[]
    span={}
    cap=0
    for b in selection['selected']:
        j=b['index']
        assert digest(q/b['exact_plan'])==b['exact_sha256']
        prefix=f'H0-{j:03d}'
        info=json.loads((q/(prefix+'.rational.json')).read_text())
        file=q/(prefix+'.rational.tsv')
        with file.open() as h:
            denom=int(h.readline())
            key=[];val=[]
            for row in h:
                a,c=row.split()
                key.append(int(a)); val.append(int(c))
        assert info['simple_raises_exact_zero']==5 and denom==int(info['shared_denominator'])
        assert len(key)==info['final_support'] and len(key)>0 and all(val)
        key=np.asarray(key,dtype=np.int64)
        assert np.all(key[1:]>key[:-1])
        k=np.searchsorted(X,key)
        assert np.all(k<len(X)) and np.array_equal(X[k],key)
        order=i[k]
        idenom=pow(denom,-1,p)
        B=np.fromiter(((v%p)*idenom%p for v in val),dtype=np.uint32,count=len(val))
        active=B!=0
        buf=np.empty(int(active.sum()),dtype=[('key','<u8'),('value','<u4')])
        buf['key']=key[active]
        buf['value']=B[active]
        assert sha256(buf.tobytes()).hexdigest()==b['vector_sha256']
        u=buf['key'].copy()
        u=(u^(u>>30))*np.uint64(0xbf58476d1ce4e5b9)
        u=(u^(u>>27))*np.uint64(0x94d049bb133111eb)
        u^=u>>31
        c=np.zeros(128,dtype=np.int64)
        np.add.at(c,(u%128).astype(np.intp),(1+(u>>32)%(p-1)).astype(np.int64)*buf['value'].astype(np.int64))
        c%=p
        assert np.array_equal(c,b['fingerprint'])
        for t,v in sorted(span.items()):
            c=(c-c[t]*v)%p
        t=int(np.flatnonzero(c)[0])
        assert t==b['piv']
        span[t]=c*pow(int(c[t]),-1,p)%p
        g=0
        for v in val:
            g=gcd(g,v)
            if g==1:break
        if g!=1:val=[v//g for v in val]
        peak=max(map(abs,val)); cap=max(cap,peak)
        bounds=rowbound*peak
        used=[]
        prod=1
        for P in primes:
            assert rowbound*P<2**63
            w=np.zeros(n,dtype=np.int64)
            w[order]=np.fromiter((v%P for v in val),dtype=np.int64,count=len(val))
            R=np.zeros(m,dtype=np.int64)
            np.add.at(R,indices,coef*w[col])
            assert not (R%P).any(),j
            used.append(P)
            prod*=P
            if prod>2*bounds:break
        assert prod>2*bounds
        kernel_indices.extend(order.astype(np.uint32).tolist())
        kernel_values.extend(val)
        kernel_ptr.append(len(kernel_indices))
        details.append(dict(index=j,integer_support=len(val),shared_projector_denominator=str(denom),
                            primitive_content=g,exact_raise_Gaussian_bound=str(bounds),verified_moduli=used,
                            gpu_full_vector_sha256=b['vector_sha256'],fingerprint_pivot=t))
        print(prefix,'literal exact zero',len(val),peak.bit_length(),'bits at',len(used),'primes',flush=True)
    name='kernel-operands.npz'
    f=out/name
    np.savez_compressed(f,indptr=np.array(kernel_ptr,dtype=np.uint64),
                        indices=np.array(kernel_indices,dtype=np.uint32),**encode_signed(kernel_values))
    receipt=dict(schema='11d-frozen-Maxwell-top-exact-B5-intertwiners-v1',
        method='25-root extremal projector with exact integer numerator replay, CUDA full vector parity and CRT literal substitution',
        raw_stage_sha256=digest(src),modular_projector_selection_sha256=digest(sel),
        cases={'H0':dict(raw_rows=m,raw_cols=n,exact_reduced_rank=n-28,exact_kernel_dimension=28,
             exact_substitution_checks=m*28,compact_kernel_file=name,
             compact_kernel_sha256=digest(f),compact_kernel_primitive_integer_columns=True,
             largest_kernel_coefficient=cap,nonzero_kernel_coefficients=len(kernel_indices))},
        fingerprint_rank=len(span),row_l1_bound=rowbound,projects=details)
    (out/'exact-kernel.json').write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print('complete independent 28-vector exact H0 frame',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('raw','replay','out'):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    run(a.raw,a.replay,a.out)
