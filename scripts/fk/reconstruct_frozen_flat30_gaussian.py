#!/usr/bin/env python3
"""Combine common-pivot Gaussian residues and propose rational coordinates."""
import argparse
from math import gcd,isqrt
from pathlib import Path

import numpy as np

from run_frozen_flat_top_leading import load,put,sh


def rational(a,m,b):
    """Bounded rational reconstruction. No success claim without substitution."""
    if not a:return (0,1)
    r,s=m,a;t,u=0,1
    while s>b:
        q,r,s=r//s,s,r%s
        t,u=u,t-q*u
    if u<0:s,u=-s,-u
    if not 1<=u<=b or abs(s)>b or gcd(s,u)!=1 or (s-a*u)%m:return None
    return s,u


def packet(folder):
    j=folder/'gaussian-residue.json';d=load(j);f=folder/'gaussian-residue.npz'
    assert d['residue_sha256']==sh(f)
    p=d['prime'];assert p%4==1 and all(p%k for k in range(3,int(p**0.5)+1,2))
    Z=np.load(f); x={s:Z[s] for s in ('weighted_source','coefficients')}
    assert all(v.ndim==2 and v.shape[1]==2 and np.max(v)<p for v in x.values())
    return d,x,sh(j)


def run(folders,out,holdout=None):
    M=1; primes=[]; evidence=[]; source=None; pivots=None; Y={}
    for f in folders:
        d,x,seal=packet(f); p=d['prime']
        assert p not in primes
        if source is None:
            source=d['source_coordinates_sha256'];pivots=d['common_pivots_sha256']
            Y={k:np.zeros(v.shape,dtype=object) for k,v in x.items()}
        else:
            assert d['source_coordinates_sha256']==source and d['common_pivots_sha256']==pivots
        inv=pow(M,-1,p)
        for k,v in x.items():
            assert Y[k].shape==v.shape
            Y[k]+=M*((v-Y[k])*inv%p)
        M*=p;primes.append(p);evidence.append(seal)
    assert len(primes)>=2
    expected=None
    if holdout is not None:
        d,x,_=packet(holdout);p=d['prime']
        assert M%p and d['source_coordinates_sha256']==source and d['common_pivots_sha256']==pivots
        expected=(p,x)
    b=isqrt((M-1)//2); summaries={}; candidates={}
    for key,a in Y.items():
        ans=[];failed=0;bad=0;nmax=dmax=0;hn=0
        c=expected[1][key].ravel() if expected else None
        for j,u in enumerate(a.ravel()):
            q=rational(int(u),M,b)
            if q is None:
                failed+=1;ans.append(None);continue
            x,y=q
            nmax=max(nmax,abs(x).bit_length());dmax=max(dmax,y.bit_length())
            if expected:
                p=expected[0]
                if y%p:
                    hn+=1;bad+=int((x-int(c[j])*y)%p!=0)
            ans.append(q)
        summaries[key]=dict(entries=a.size,failed_reconstruction=failed,
            max_candidate_numerator_bits=nmax,max_candidate_denominator_bits=dmax,
            holdout_comparable=hn,holdout_disagreements=bad)
        if not failed and not bad and (expected is None or hn==a.size):candidates[key]=ans
    report=dict(primes=primes,prime_product=str(M),prime_product_bits=M.bit_length(),
        symmetric_bound=str(b),common_pivots_sha256=pivots,source_coordinates_sha256=source,
        input_receipts_sha256=evidence,holdout_prime=expected[0] if expected else None,
        reconstruction=summaries,complete_candidate=len(candidates)==len(Y),
        characteristic_zero_claim=False)
    if len(candidates)==len(Y):
        # Save rational strings, preserving arbitrary-size numerators and denominators.
        import gzip,json
        dst=out.with_suffix('.candidate.json.gz')
        with gzip.open(dst,'wt') as f:
            json.dump({k:{'shape':list(Y[k].shape),'values':v} for k,v in candidates.items()},f)
        report['candidate_sha256']=sh(dst);report['candidate_file']=dst.name
    put(out,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path);p.add_argument('folders',nargs='+',type=Path)
    p.add_argument('--holdout',type=Path)
    run(**vars(p.parse_args()))
