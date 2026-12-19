#!/usr/bin/env python3
"""Exact third-band reconstruction and witness in the earlier 71-input subspace."""

import argparse
from fractions import Fraction as Q
import json
from math import lcm
from pathlib import Path

import numpy as np

from reconstruct_frozen_Maxwell_degree31 import (
    Z, crt, evaluate, gaussian_solve, independent, metric_rows, modvec, numbers,
)
from solve_frozen_Maxwell_global_metric_bands import gmul,gdiv,gsub,nonzero
from transport_frozen_Maxwell_receivers import digest


def combine(root,capacity,packet,weighted):
    p0=capacity['primes']
    ds=capacity['denominator']
    M=1
    folded={}
    files={}
    for p in p0:
        two=[]
        for sign in ('plus','minus'):
            a=root/f'{p}-{sign}'
            rec=json.loads((a/'device.json').read_text())
            data=a/'rows.npz'
            assert rec['prime']==p and rec['residue_sha256']==digest(data)
            assert rec['packet_sha256']==digest(packet) and rec['weighted_sha256']==digest(weighted)
            assert rec['columns']==71 and rec['max_dot_bound']<2**24
            files[f'{p}-{sign}']=rec['residue_sha256']
            two.append((rec['i_residue'],data))
        (i,f),(j,g)=two
        assert (i+j)%p==0 and i*i%p==p-1
        with np.load(f) as a,np.load(g) as b:
            for k,num in ds.items():
                # Only the exact normalization row is needed from A3.
                x,y=a[k].astype(np.int64),b[k].astype(np.int64)
                if k=='A3':
                    x,y=x[:1],y[:1]
                if k not in folded:
                    folded[k]=[np.zeros(x.shape,dtype=np.int64) for _ in range(2)]
                r0=(x+y)*(num*pow(2,-1,p)%p)%p
                r1=(x-y)*(num*pow(2*i,-1,p)%p)%p
                for m,r in enumerate((r0,r1)):
                    q=folded[k][m]
                    if q.dtype!=object and M*p>=2**62:
                        q=q.astype(object)
                    folded[k][m]=q+M*((r-q%p)*pow(M,-1,p)%p)
        M*=p
        print('weighted CRT',p,M.bit_length(),flush=True)
    assert M==int(capacity['prime_product'])
    for k,(a,b) in folded.items():
        cap=int(capacity['absolute_numerator_bound'][k])
        assert M>2*cap
        aa,bb=(np.where(v>M//2,v-M,v) for v in (a,b))
        measured=max(np.abs(aa).max(initial=0),np.abs(bb).max(initial=0))
        assert measured<=cap,(k,int(measured),cap,M)
        folded[k]=(aa,bb)
    return folded,files


def full_inverse_small(A,B):
    n=len(A)
    M=[[tuple(map(Q,v)) for v in x+y] for x,y in zip(A,B,strict=True)]
    for j in range(n):
        i=next(k for k in range(j,n) if nonzero(M[k][j]))
        M[i],M[j]=M[j],M[i]
        d=M[j][j]
        M[j]=[gdiv(x,d) for x in M[j]]
        for k in range(n):
            if k!=j and nonzero(M[k][j]):
                c=M[k][j]
                M[k]=[gsub(x,gmul(c,y)) for x,y in zip(M[k],M[j],strict=True)]
    return [row[n:] for row in M]


def certify_span(a,b):
    alt=(a%257+16*(b%257))%257
    rows,cols=independent(alt)
    mat=[[(a[k,j],b[k,j]) for j in cols] for k in rows]
    rhs=[list(zip(a[k],b[k],strict=True)) for k in rows]
    sol=np.array(full_inverse_small(mat,rhs),dtype=object)
    c,d=a[:,cols],b[:,cols]
    for j in range(a.shape[1]):
        x=sol[:,j]
        m=lcm(*(z.denominator for q in x for z in q))
        r=np.array([int(k*m) for k,_ in x],dtype=object)
        i=np.array([int(k*m) for _,k in x],dtype=object)
        assert np.array_equal(c@r-d@i,a[:,j]*m)
        assert np.array_equal(c@i+d@r,b[:,j]*m)
    return rows,cols,sol


def trim(a,b):
    take=np.flatnonzero(np.any((a!=0)|(b!=0),axis=1))
    return a[take],b[take],take


def document_pair(j,c,j0,k):
    return [[int(j+x),str(q),str(z)] for x,(q,z) in enumerate(k) if q or z]


def run(root,capacity_file,packet,weights,prior,R28,upper_metric,out):
    cap=json.loads(capacity_file.read_text())
    assert cap['input_sha256']==dict(packet=digest(packet),weights=digest(weights))
    F,files=combine(root,cap,packet,weights)
    old=json.loads((prior/'exact-first-descendant.json').read_text())
    _,r,i,_,_,_=crt(prior/'CRT',prior,json.loads((prior/'CRT-capacity.json').read_text()))
    row_no=np.load(prior/'run257/degree31-residues.npz')['indices']
    assert len(r)==len(row_no)
    want=[int(np.searchsorted(row_no,q)) for q in old['descendant_selected_rows']]
    assert all(row_no[j]==q for j,q in zip(want,old['descendant_selected_rows'],strict=True))
    m=list(metric_rows(R28,upper_metric))
    mr,_=independent(map(modvec,m),9)
    assert len(mr)==9
    first=[list(zip(r[k],i[k])) for k in want]+[m[k] for k in mr]
    u=np.array(first,dtype=object)
    part=[(u[...,0],u[...,1])]
    row_counts={}
    for k in ('D29','E29','Metric26','Metric24'):
        aa,bb,ix=trim(*F[k])
        row_counts[k]=int(len(ix))
        part.append((aa,bb))
    a,b=(np.concatenate([v[n] for v in part]).astype(object,copy=False) for n in (0,1))
    rows,cols,rel=certify_span(a,b)
    assert len(rows)==34
    J=[list(zip(a[k],b[k])) for k in rows]+[list(zip(F['A3'][0][0],F['A3'][1][0]))]
    _,piv=independent(map(modvec,J))
    assert len(piv)==35
    d=cap['denominator']['A3']
    assert evaluate(J[-1],{1:(18,0),2:(1,0)})==(53760*d,0)
    y=gaussian_solve([[v[j] for j in piv] for v in J],[Z]*34+[(-2*d,0)])
    h=dict(zip(piv,y,strict=True))
    assert all(evaluate(row,h)==Z for row in J[:-1])
    assert evaluate(J[-1],h)==(-2*d,0)
    x={j:(Q(q),Q(z)) for j,q,z in old['normalized_witness_in_integer_source_frame']}
    old_fail={}
    for k in ('D29','E29','Metric26','Metric24'):
        aa,bb=F[k]
        nz=sum(evaluate(list(zip(q,w)),x)!=Z for q,w in zip(aa,bb) if np.any(q) or np.any(w))
        old_fail[k]=nz
    out.write_text(json.dumps(dict(
        schema='11d-frozen-Maxwell-third-band-exact-71-witness-v1',
        input_sha256=dict(capacity=digest(capacity_file),packet=digest(packet),weights=digest(weights),
            older_exact=digest(prior/'exact-first-descendant.json'),metric_R28=digest(R28),
            upper_metric=digest(upper_metric)),field_hashes=files,nonzero_exact_rows=row_counts,
        rank_joint_old_and_new=34,rank_with_normalization=35,
        normalized_affine_dimension_in_this_subspace=36,
        row_span_verified_cells=int(a.size),pivot_rows=rows,pivot_columns=cols,
        rank_span_relation_coefficients=[[[str(q),str(z)] for q,z in row] for row in rel],
        certified_exact_normalized_witness=numbers(h),old_witness_nonzero_rows=old_fail,
        source_slot_scope=('All 71 certified earlier covariants, with degree-three input set '
            'to zero. Existence through these bands is unconditional in the larger source, '
            'while the 176-input nullspace dimension is not claimed.'),
        ),indent=2,sort_keys=True)+'\n')
    print('rank 34, normalized rank 35, exact 71-input witness',len(numbers(h)),
          'old failed',old_fail,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('root','capacity','packet','weights','prior','R28','upper_metric','out'):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    run(a.root,a.capacity,a.packet,a.weights,a.prior,a.R28,a.upper_metric,a.out)
