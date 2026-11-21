#!/usr/bin/env python3
"""Probe asymmetric fractions and weighted FLINT lattices on fixed PBW30 coordinates."""
import argparse
from functools import reduce
from itertools import combinations, product
import math
from pathlib import Path
import random
import subprocess
import time

from reconstruct_frozen_flat30_gaussian import packet
from run_frozen_flat_top_leading import load, put, sh


def rational(a,m,nmax,dmax):
    if not a:return (0,1)
    r,s=m,a;t,u=0,1
    while s>nmax:
        q,r,s=r//s,s,r%s
        t,u=u,t-q*u
    if u<0:s,u=-s,-u
    if not (1<=u<=dmax and abs(s)<=nmax and math.gcd(s,u)==1 and (s-a*u)%m==0):
        return None
    return s,u


def rational_rectangles(a,m,bounds):
    """Reuse the same Euclidean trajectory across all numerator bounds."""
    r,s=m,a;t,u=0,1
    if a==0:
        return [(0,1) for _ in bounds]
    result=[None]*len(bounds)
    for j,(N,D) in sorted(enumerate(bounds),key=lambda q:-q[1][0]):
        while s>N:
            q,r,s=r//s,s,r%s
            t,u=u,t-q*u
        n,d=(s,u) if u>0 else (-s,-u)
        if 1<=d<=D and math.gcd(n,d)==1 and (n-a*d)%m==0:
            result[j]=(n,d)
    return result


def flint(reducer,v,M,wc,wn):
    size=len(v)+1
    B=[[wc,*[wn*(x if x<=M//2 else x-M) for x in v]]]
    B.extend([[wn*M if i==j else 0 for i in range(size)] for j in range(1,size)])
    inp=str(size)+'\n'+'\n'.join(' '.join(map(str,b)) for b in B)+'\n'
    result=subprocess.check_output([str(reducer)],input=inp,text=True)
    out=[list(map(int,line.split())) for line in result.splitlines()]
    assert len(out)==size and all(len(x)==size for x in out)
    for q in out:
        assert q[0]%wc==0
        assert all(z%wn==0 and (z//wn-(q[0]//wc)*a)%M==0 for a,z in zip(v,q[1:],strict=True))
    return [x[0]//wc for x in out]


def clustered_denominators(y,fractions,M):
    """Return coherent partial denominators, without pooling distinct noise."""
    counts={}
    for j,(_,d) in fractions.items():
        if d>1:counts.setdefault(d,set()).add(y[j])
    ds=sorted(counts)
    limit=max(32,M.bit_length()//40)
    edges={d:set() for d in ds}
    for i,d in enumerate(ds):
        for e in ds[:i]:
            if math.gcd(d,e).bit_length()>=limit:
                edges[d].add(e);edges[e].add(d)
    out=set()
    for d,v in counts.items():
        if len(v)>=2 and d.bit_length()<M.bit_length()-4:
            out.add(d)
    visited=set()
    for d in ds:
        if d in visited:continue
        group={d};to_do=[d]
        while to_do:
            nxt=edges[to_do.pop()]-group
            group.update(nxt);to_do.extend(nxt)
        visited.update(group)
        if len(set().union(*(counts[x] for x in group)))<3:continue
        common=1
        for x in group:
            common=math.lcm(common,x)
            if common.bit_length()>=M.bit_length()-4:break
        else:
            out.add(common)
    return sorted(out)


def scaled_denominator_candidates(y, initial, held, M):
    m=M.bit_length()
    bounds=[]
    for bits in sorted({m//4,m//2,3*m//4,7*m//8}):
        N=(1<<bits)-1;D=(M-1)//(2*N)
        assert 2*N*D<M
        bounds.append((N,D))
    guessed=set()
    # Use the largest independently coherent groups first. The cap only
    # affects heuristic search; it does not enter any rank or lift proof.
    for seed in sorted(initial,key=lambda x:(-x.bit_length(),x))[:16]:
        if any(seed%p==0 for p,_,_ in held) or math.gcd(seed,M)!=1:continue
        z=[(a*seed)%M for a in y]
        fractions={}
        for j,a in enumerate(z):
            if a in (0,1,M-1):
                continue
            for x in rational_rectangles(a,M,bounds):
                if x is None:continue
                v,d=x
                if any(d%p==0 or (v-seed*values[j]*d)%p for p,values,_ in held):continue
                if j not in fractions or max(map(abs,x))<max(map(abs,fractions[j])):
                    fractions[j]=x
        new=clustered_denominators(z,fractions,M)
        useful={i for i,a in enumerate(z) if a not in (0,1,M-1)}
        if useful<=fractions.keys():
            new.append(math.lcm(*(d for _,d in fractions.values())))
        guessed.add(seed)
        guessed.update(seed*d for d in new if (seed*d).bit_length()<=m-4)
    return guessed


def run(power,reducer,out,training,holdout,dimensions,trials,fractions_only=False):
    begin=time.monotonic()
    q=load(power)
    p=q['prime']; k=q['exponent']; M=int(q['modulus']); assert M==p**k
    y=list(map(int,q['coefficients']))
    assert len(y)==math.prod(q['coefficient_shape']) and all(0<=a<M for a in y)
    pivot,coords=(q[k] for k in ('common_pivots_sha256','source_coordinates_sha256'))
    fit=[]; held=[]
    for f in training:
        b,x,h=packet(f);d=b['prime']
        assert M%d and pivot==b['common_pivots_sha256'] and coords==b['source_coordinates_sha256']
        a=list(map(int,x['coefficients'].ravel())); assert len(a)==len(y)
        u=pow(M,-1,d)
        y=[b+M*((a-b)*u%d) for a,b in zip(a,y,strict=True)]
        M*=d;fit.append(dict(prime=d,receipt_sha256=h))
    for f in holdout:
        b,x,h=packet(f);d=b['prime']
        assert M%d and pivot==b['common_pivots_sha256'] and coords==b['source_coordinates_sha256']
        assert not b.get('inferred_from_one_embedding',False) and len(b['fields'])==2
        a=list(map(int,x['coefficients'].ravel()));assert len(a)==len(y)
        held.append((d,a,h))
    assert held and len(set(d for d,_,_ in held))==len(held)
    m=M.bit_length(); useful=[j for j,v in enumerate(y) if v not in (0,1,M-1)]
    fractions={}
    bounds=[]
    for bits in sorted(set([m//5,m//3,m//2,2*m//3,4*m//5])):
        N=(1<<bits)-1;D=(M-1)//(2*N)
        assert 2*N*D<M
        bounds.append((N,D))
    saved={}
    for i,a in enumerate(y):
        if a not in saved:saved[a]=rational_rectangles(a,M,bounds)
        for x in saved[a]:
            if x is None:continue
            n,d=x
            if any(d%p==0 or (n-v[i]*d)%p for p,v,_ in held):continue
            if i not in fractions or max(map(abs,x))<max(map(abs,fractions[i])):fractions[i]=x
    rng=random.Random(729148);S=set();counts=[]
    distinct=sorted(set(y[i] for i in useful))
    reducer=reducer.resolve(strict=True)
    shifts=(0,max(1,m//16),-max(1,m//16))
    for dim,shift in product(() if fractions_only else dimensions,shifts):
        if dim>len(distinct):continue
        for _ in range(trials):
            D=flint(reducer,rng.sample(distinct,dim),M,1<<max(shift,0),1<<max(-shift,0))
            S.update(abs(d) for d in D if d)
            for a,b in combinations(D[:min(len(D),8)],2):
                S.update(abs(d) for d in (a+b,a-b) if d)
        counts.append(dict(dimension=dim+1,scaling_shift=shift,trials=trials))
    if len(fractions)==len(y):
        S.add(reduce(math.lcm,(d for _,d in fractions.values()),1))
    cluster=[]
    expanded=set()
    if q.get('schema','').startswith('11d-PBW28-'):
        cluster=clustered_denominators(y,fractions,M)
        expanded=scaled_denominator_candidates(y,cluster,held,M)
        S.update(cluster);S.update(expanded)
    V=[]
    def numerator(a,d):
        z=a*d%M
        return z-M if z>M//2 else z
    used=set(useful)
    order=[*useful,*(j for j in range(len(y)) if j not in used)]
    for d in sorted(S):
        if math.gcd(d,M)!=1:continue
        if any(d%p==0 or any((numerator(y[i],d)-v[i]*d)%p for i in order) for p,v,_ in held):continue
        V.append(d)
    put(out,dict(schema='11d-frozen-flat30-high-precision-coefficient-probe-v1',
        prime_power_sha256=sh(power),prime_product_bits=m,prime_power_exponent=k,
        common_pivots_sha256=pivot,source_coordinates_sha256=coords,
        field_receipts=fit,holdouts=[dict(prime=p,receipt_sha256=h) for p,_,h in held],
        independent_candidate_fraction_count=len(fractions),
        nontrivial_candidate_fraction_count=sum(j in fractions for j in useful),nontrivial_entries=len(useful),
        first_accepted_nontrivial_fractions=[
            [j,str(fractions[j][0]),str(fractions[j][1])] for j in useful if j in fractions][:8],
        normalized_entries=len(y),parameter_grid=counts,denominators_probed=len(S),
        fractions_only=fractions_only,
        coherent_partial_denominator_count=len(cluster),scaled_coherent_candidate_count=len(expanded),
        first_coefficient_consistent_denominators=[str(v) for v in V[:32]],
        all_shared_denominator_successes=len(V),reducer_sha256=sh(reducer),
        wall_seconds=time.monotonic()-begin,full_source_reconstruction_claim=False,
        characteristic_zero_claim=False))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('power','reducer','out'):p.add_argument(k,type=Path)
    p.add_argument('training',type=Path,nargs='*')
    p.add_argument('--holdout',type=Path,nargs='+',required=True)
    p.add_argument('--dimensions',type=int,nargs='+',default=(5,9,14,21))
    p.add_argument('--trials',type=int,default=3)
    p.add_argument('--fractions-only',action='store_true')
    run(**vars(p.parse_args()))
