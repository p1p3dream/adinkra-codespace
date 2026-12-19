#!/usr/bin/env python3
"""Certify rational-height exclusions for a fixed prime-power normalization."""

import argparse
import hashlib
import math
from pathlib import Path

from run_frozen_flat_top_leading import load, put, sh


def convergents(a, M, N, D):
    # For a/d congruence written as n=d*a-k*M, 2*N*D<M implies
    # |a/M-k/d|<1/(2*d*d). Every permissible k/d is a convergent.
    assert 0<=a<M and 2*N*D<M
    if not a:
        return 1, (0,1), hashlib.sha256(b'0/1\n').hexdigest()
    r,s=M,a
    t,u=0,1
    best=None
    count=0
    trace=hashlib.sha256()
    while s and abs(u)<=D:
        n,d=(s,u) if u>0 else (-s,-u)
        assert d>0 and (n-d*a)%M==0
        trace.update(f'{n}/{d}\n'.encode())
        count+=1
        if abs(n)<=N and math.gcd(n,d)==math.gcd(d,M)==1:
            assert best is None or best==(n,d)
            best=n,d
        q,r,s=r//s,s,r%s
        t,u=u,t-q*u
    return count,best,trace.hexdigest()


def run(export,status,out,denominator_bits):
    a,b=load(export),load(status)
    assert a['digit_status_sha256']==sh(status)
    k=a['exponent']; p=a['prime']
    assert [k,p]==[b['digits_verified'],b['prime']]
    assert a['digit_sha256']==[x.get('digit_sha256',x.get('sha256')) for x in b['digits']]
    M=int(a['modulus'])
    assert M==p**k and M.bit_length()==b['modulus_bits']
    values=list(map(int,a['coefficients']))
    assert len(values)==math.prod(a['coefficient_shape']) and all(0<=z<M for z in values)
    useful=[(j,v) for j,v in enumerate(values) if v not in (0,1,M-1)]
    # Symmetric bound plus requested asymmetric rectangles.
    X=math.isqrt((M-1)//2)
    rectangles=[(X,X)]
    for bits in denominator_bits:
        D=(1<<bits)-1
        N=(M-1)//(2*D)
        assert N>0
        rectangles.append((N,D))
    tests=[]
    for N,D in rectangles:
        found=None
        for j,z in useful:
            count,v,h=convergents(z,M,N,D)
            if v is None:
                found=dict(flat_index=j,gaussian_coordinate=j//2,component=j%2,
                    trained_residue=str(z),convergents_seen=count,continued_fraction_sha256=h)
                break
        tests.append(dict(numerator_bound=str(N),denominator_bound=str(D),
            numerator_bound_bits=N.bit_length(),denominator_bound_bits=D.bit_length(),
            at_least_one_component_excluded=found is not None,exclusion=found))
    put(out,dict(schema='frozen-flat-fixed-normalization-prime-power-height-v1',
        prime=p,digits=k,modulus_bits=M.bit_length(),rectangles=tests,
        normalized_coefficient_export_sha256=sh(export),digit_status_sha256=sh(status),
        pivot_sha256=a['common_pivots_sha256'],source_coordinate_sha256=a['source_coordinates_sha256'],
        characteristic_zero_nonexistence_claim=False))


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('export','status','out'):
        a.add_argument(k,type=Path)
    a.add_argument('--denominator-bits',nargs='*',type=int,default=[])
    run(**vars(a.parse_args()))
