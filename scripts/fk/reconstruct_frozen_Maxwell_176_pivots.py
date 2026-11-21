#!/usr/bin/env python3
"""Bounded Gaussian reconstruction of the 176-input square candidate system."""
import argparse
from fractions import Fraction as Q
import json
from math import prod
from pathlib import Path

import numpy as np

from reconstruct_frozen_Maxwell_degree31 import evaluate,gaussian_solve,independent,modvec,numbers
from transport_frozen_Maxwell_receivers import digest


def residues(root,cap,export,column_count=176):
    M=1
    out={}
    hashes={}
    for p in cap['primes']:
        two=[]
        for s in ('plus','minus'):
            x=root/f'{p}-{s}'
            d=json.loads((x/'device.json').read_text())
            f=x/'rows.npz'
            assert d['residue_sha256']==digest(f) and d['prime']==p and d['columns']==column_count
            assert d['packet_sha256']==cap['input_sha256']['packet']
            assert d['weighted_sha256']==cap['input_sha256']['weights']
            assert d['max_dot_bound']<2**24
            two.append((d['i_residue'],f))
            hashes[f'{p}-{s}']=d['residue_sha256']
        (i,u),(j,v)=two
        assert (i+j)%p==0 and i*i%p==p-1
        with np.load(u) as x,np.load(v) as y:
            assert set(export)==set(x.files)==set(y.files)
            for k,which in export.items():
                a,b=x[k].astype(np.int64),y[k].astype(np.int64)
                assert a.shape==b.shape==(len(which),column_count)
                n=cap['denominator'][k]
                f=(a+b)*(n*pow(2,-1,p)%p)%p
                g=(a-b)*(n*pow(2*i,-1,p)%p)%p
                old=out.setdefault(k,[np.zeros(f.shape,dtype=object),np.zeros(f.shape,dtype=object)])
                for t,c in enumerate((f,g)):
                    a=old[t]
                    old[t]=a+M*((c-a%p)*pow(M,-1,p)%p)
        M*=p
        print(p,'CRT bits',M.bit_length(),flush=True)
    assert M==prod(cap['primes'])==int(cap['prime_product'])
    for k in out:
        bd=int(cap['absolute_numerator_bound'][k])
        assert M>2*bd
        out[k]=[np.where(x>M//2,x-M,x) for x in out[k]]
        assert max(np.abs(x).max(initial=0) for x in out[k])<=bd
    return out,hashes


def run(root,capacity,export_file,rank,upper,field,out):
    cap=json.loads(capacity.read_text())
    ex=json.loads(export_file.read_text())
    a=json.loads(rank.read_text())
    A,hashes=residues(root,cap,ex)
    n=cap['denominator']['A3']
    rhs=(-2*n,0)
    u=[[(int(x),int(y)) for x,y in r]+[(0,0)]*105 for r in json.loads(upper.read_text())['rows']]
    coords={(k,j):list(zip(A[k][0][i],A[k][1][i],strict=True))
            for k,v in ex.items() for i,j in enumerate(v)}
    for j,v in enumerate(u):coords['upper',j]=v
    eqs=a['actual_constraint_pivot_rows']+[['A3',0]]
    M=[coords[tuple(k)] for k in eqs]
    rows,c=independent(map(modvec,M))
    assert len(M)==len(c)==88 and rows==list(range(88))
    Sq=[[v[j] for j in c] for v in M]
    Y=gaussian_solve(Sq,[(0,0)]*87+[rhs])
    test=dict(zip(c,Y,strict=True))
    assert all(evaluate(r,test)==(0,0) for r in M[:-1]) and evaluate(M[-1],test)==rhs
    f=np.load(field)
    p,i=257,16
    def vmod(x):
        x=Q(x)
        return x.numerator*pow(x.denominator,-1,p)%p
    X=np.zeros(176,dtype=np.int64)
    for j,(u,v) in test.items():X[j]=(vmod(u)+i*vmod(v))%p
    const={}
    for k in f.files:
        R=f[k].astype(np.int64)%p
        if k=='A3':
            assert (int(R[0]@X)%p)==(-2)%p
        else:
            y=int(np.count_nonzero((R@X)%p))
            assert not y,k
            const[k]=len(R)
    out.write_text(json.dumps(dict(schema='11d-frozen-Maxwell-176-rational-D25-candidate-v1',
        verified_characteristic_zero_subsystem_rows=88,selected_source_columns=c,
        candidate=numbers(test),rhs=list(map(str,rhs)),
        full_residue_replay_at_257=const,
        hashes=dict(capacity=digest(capacity),row_export=digest(export_file),rank=digest(rank),
                    upper=digest(upper),complete_modular_field=digest(field),device_pivot_fields=hashes),
        scope='Rational candidate solves the 88 selected rows exactly. Full residual is verified only at the named field; a characteristic-zero bound across the complete residual is still required.'),
        indent=2,sort_keys=True)+'\n')
    print('bounded Gaussian candidate',sum(bool(a or b) for a,b in Y),'terms',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('root','capacity','export','rank','upper','field','out'):p.add_argument(k,type=Path)
    a=p.parse_args()
    run(a.root,a.capacity,a.export,a.rank,a.upper,a.field,a.out)
