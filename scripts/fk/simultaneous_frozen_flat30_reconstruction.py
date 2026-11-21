#!/usr/bin/env python3
"""Try common-denominator reconstruction, with truly held-out residue tests."""
import argparse
from fractions import Fraction as Q
from math import gcd
from pathlib import Path
import random

import numpy as np

from reconstruct_frozen_flat30_gaussian import packet
from run_frozen_flat_top_leading import put,sh


def gram(B):
    n=len(B);G=[];mu=[[Q(0)]*n for _ in range(n)];d=[]
    for i,x in enumerate(B):
        v=list(map(Q,x))
        for j,g in enumerate(G):
            q=sum(a*b for a,b in zip(x,g,strict=True))/d[j]
            mu[i][j]=q
            v=[a-q*b for a,b in zip(v,g,strict=True)]
        z=sum(k*k for k in v)
        assert z>0
        d.append(z);G.append(v)
    return mu,d


def reduce_lattice(B):
    mu,d=gram(B);k=1
    while k<len(B):
        for j in range(k-1,-1,-1):
            q=round(mu[k][j])
            if q:
                B[k]=[x-q*y for x,y in zip(B[k],B[j],strict=True)]
                mu[k][j]-=q
                for l in range(j):mu[k][l]-=q*mu[j][l]
        if d[k]>=(Q(3,4)-mu[k][k-1]**2)*d[k-1]:
            k+=1
        else:
            B[k-1],B[k]=B[k],B[k-1]
            a=k-1
            before=mu[k][a]
            old_a,old_k=d[a],d[k]
            new_a=old_k+before**2*old_a
            d[a],d[k]=new_a,old_a*old_k/new_a
            after=before*old_a/new_a
            for j in range(a):
                mu[a][j],mu[k][j]=mu[k][j],mu[a][j]
            mu[k][a]=after
            for i in range(k+1,len(B)):
                previous=mu[i][k]
                mu[i][k]=mu[i][a]-before*previous
                mu[i][a]=previous+after*mu[i][k]
            k=max(k-1,1)
    # Exact recomputation is cheap once, and protects the incremental arithmetic.
    assert (mu,d)==gram(B)
    return B


def denominators(A,M):
    n=len(A)+1
    D=[[1]+[a if a<=M//2 else a-M for a in A]]
    for j in range(1,n):D.append([M if k==j else 0 for k in range(n)])
    rows=reduce_lattice(D)
    return [abs(x[0]) for x in rows if x[0] and gcd(x[0],M)==1]


def run(folders,holdout,out,dimension=7,trials=6,prime_power=None):
    assert dimension>=3 and 2<=trials<=40
    M=1;Y={};ps=[];ev=[];anchor=None;power=None
    if prime_power is not None:
        from verify_frozen_flat30_prime_power import assemble
        root,digits=prime_power
        D,Z,Y,M=assemble(root,digits,coefficients_only=True)
        anchor=(Z['source_coordinates_sha256'],Z['common_pivots_sha256'])
        power=dict(prime=D['prime'],exponent=D['digits_verified'],status_sha256=sh(digits/'prime-power-status.json'))
        assert M==power['prime']**power['exponent']
    for f in folders:
        z,x,h=packet(f)
        p=z['prime']
        key=(z['source_coordinates_sha256'],z['common_pivots_sha256'])
        if anchor is None:
            anchor=key;Y={'coefficients':np.zeros(x['coefficients'].shape,dtype=object)}
        else:assert key==anchor
        inv=pow(M,-1,p)
        v=x['coefficients']; k='coefficients'
        assert v.shape==Y[k].shape
        Y[k]+=M*((v-Y[k])*inv%p)
        M*=p;ps.append(p);ev.append(h)
    Z=[]
    for f in holdout:
        z,x,h=packet(f)
        assert M%z['prime'] and (z['source_coordinates_sha256'],z['common_pivots_sha256'])==anchor
        Z.append((z['prime'],x,h))
    assert Z
    a=sorted(set(int(v) for v in Y['coefficients'].ravel() if v and v!=M-1))
    assert len(a)>=dimension
    rng=random.Random(817341)
    ds=set()
    for i in range(trials):
        ds.update(denominators(rng.sample(a,dimension),M))
    def centered(r,d):
        w=int(r)*d%M
        return w-M if w>M//2 else w
    def agrees(key,d,small=False):
        flat=Y[key].ravel()
        for prime,u,_ in Z:
            if d%prime==0:return False
            y=u[key].ravel()
            ids=np.linspace(0,len(y)-1,min(len(y),1024),dtype=np.int64) if small else range(len(y))
            if any((centered(flat[i],d)-d*int(y[i]))%prime for i in ids):return False
        return True
    initial=[d for d in sorted(ds) if agrees('coefficients',d)]
    wins=[]
    if initial:
        key='weighted_source';M0=1
        if power is not None:
            C,_,q,M0=assemble(root,digits,power['exponent'])
            Y[key]=q[key]
        for f in folders:
            z,x,_=packet(f);p=z['prime']
            v=x[key]
            if key not in Y:Y[key]=np.zeros(v.shape,dtype=object)
            Y[key]+=M0*((v-Y[key])*pow(M0,-1,p)%p);M0*=p
        assert M==M0
        for d in initial:
            if agrees(key,d,True) and agrees(key,d):
                wins.append(d)
    Q=dict(primes=ps,prime_product_bits=M.bit_length(),number_of_lattice_trials=trials,
         dimension_of_lattice=dimension+1,denominators_tried=len(ds),
         coefficient_holdout_passes=len(initial),simultaneous_full_holdout_passes=len(wins),
         holdouts=[dict(prime=p,receipt_sha256=h) for p,_,h in Z],input_receipts_sha256=ev,
         source_coordinates_sha256=anchor[0],common_pivots_sha256=anchor[1],
         complete_candidate=False,characteristic_zero_claim=False)
    if power is not None:Q['prime_power']=power
    if wins:
        import gzip,json
        d=min(wins);res={}
        for k,v in Y.items():
            entries=[]
            for x in v.ravel():
                n=centered(x,d);g=gcd(n,d);entries.append((n//g,d//g))
            res[k]=dict(shape=list(v.shape),values=entries)
        f=out.with_suffix('.candidate.json.gz')
        with gzip.open(f,'wt') as g:json.dump(res,g)
        Q.update(complete_candidate=True,candidate_sha256=sh(f),candidate_file=f.name,
                 common_denominator_bits=d.bit_length())
    put(out,Q)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path);p.add_argument('folders',nargs='*',type=Path)
    p.add_argument('--prime-power',nargs=2,type=Path,metavar=('ROOT','DIGITS'))
    p.add_argument('--holdout',nargs='+',required=True,type=Path)
    p.add_argument('--dimension',type=int,default=7);p.add_argument('--trials',type=int,default=6)
    run(**vars(p.parse_args()))
