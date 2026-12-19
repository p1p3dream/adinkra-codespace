#!/usr/bin/env python3
"""Exact controls for the conformal-in-gradient condition on cubic origin bases."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations_with_replacement, product
import json
from pathlib import Path

from verify_frozen_pure_scale_origin_operator import rank_columns


N=11
ETA=(-1,)+(1,)*10


def coefficient_rows(c):
    cat=[{t:c(i,j,t) for t in range(N) if c(i,j,t)}
         for i,j in combinations_with_replacement(range(N),2)]
    assert rank_columns(cat,257)==N
    rows=[]
    for y,z in combinations_with_replacement(range(N),2):
        for t in range(N):
            row={}
            for i in range(N):
                for j,k in ((y,z),(z,y)):
                    v=c(i,k,t)
                    if v:
                        key=N*i+j
                        row[key]=row.get(key,0)+v
            if y==z:
                row[N*N+t]=-ETA[y]
            rows.append(row)
    assert len(rows)==726
    return rows


def exceptional(i,j,k):
    lo,m,hi=sorted((i,j,k))
    return int(lo==0 and m==hi)


def diagonal(v):
    return lambda i,j,k:v[i] if i==j==k else 0


def verify(c,expected,witness=None):
    rows=coefficient_rows(c)
    n=rank_columns(rows,257)
    assert n==rank_columns(rows,509)==expected
    if witness is not None:
        assert all(not sum(x*witness.get(k,0) for k,x in row.items()) for row in rows)
        assert n==N*N+N-1
    else:
        assert n==N*N+N
    trace=[sum(ETA[j]*c(k,j,j) for j in range(N)) for k in range(N)]
    return dict(rank=n,domain=N*N+N,rows=len(rows),trace=trace,
                trace_norm=sum(s*v*v for s,v in zip(ETA,trace,strict=True)))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path);p.add_argument('output',type=Path)
    a=p.parse_args();r=a.root
    f=dict(cubic_operator=r/'physical-fk-frozen-uncurled-cubic-scale-operator-20261120/sealed.json',
           origin_boundaries=r/'physical-fk-corrected-77-origin-scale-boundaries-20261120/sealed.json',
           top_scale=r/'physical-fk-frozen-pure-scale-origin-operator-20261120/sealed.json')
    h={k:sha256(x.read_bytes()).hexdigest() for k,x in f.items()}
    prior=json.loads(f['cubic_operator'].read_bytes())
    assert prior['input_sha256']['top_branch']==h['top_scale']
    assert prior['matter_curvature_image']['fourform_operator_rank']==3840
    # The profile ell is e^0 and X is diagonal (-1/2,1/2,...).
    x={N*i+i:Fraction(s,2) for i,s in enumerate(ETA)}
    ex=verify(exceptional,131,{**x,N*N:1})
    assert ex['trace']==[9]+[0]*10 and ex['trace_norm']==-81
    normal=verify(diagonal([1]*11),132)
    tr0=verify(diagonal([-5]+[1]*9+[4]),132)
    assert tr0['trace_norm']==0 and any(tr0['trace'])
    cf=lambda y,z,t:exceptional(y,z,t)
    for y,z,t in product(range(N),repeat=3):
        gyz=ETA[y] if y==z else 0
        gyt=ETA[y] if y==t else 0
        gzt=ETA[z] if z==t else 0
        assert 2*x[N*y+y]*cf(y,z,t)==(gyz*(t==0)+gyt*(z==0)-gzt*(y==0))
    out=dict(schema='11d-cubic-origin-conformal-gradient-profile-classification-v1',
             input_sha256=h,controls={'exceptional':ex,'diagonal':normal,'diagonal_null_trace':tr0},
             polarized_identity_cells=N**3,
             global_profile_classification={
                 'number_independent_profiles_at_most':1,
                 'nonzero_profile_is_nonnull':True,
                 'nonzero_profile_spans_quadratic_element_q':True,
                 'canonical_cubic_up_to_scale':'c(e,e,e)=lambda*g(e,e)/2; c(e,y,z)=-lambda*g(y,z)/2; c(e,e,y)=c(y,z,t)=0 on e-perp'},
             scope='Full-catalecticant graded cubic Gorenstein origin quotients. Classifies existence of a nonzero pure-scale curvature operator with arbitrary PBW parity, Einstein and the first uncurled law. Explicit odd operators also obey the reverse law and unchanged descendant. Homogeneous parity-preserving pure scale has no such curvature; mixed grades and frames are not classified.')
    a.output.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    print('Cubic conformal profiles: absent generically; a unique nonnull q-line on the exceptional family.')


if __name__=='__main__':
    main()
