#!/usr/bin/env python3
"""Exact sparse compression and kernel replay for the literal B5 raises."""

import argparse
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import lcm, gcd
from pathlib import Path
import numpy as np

from seal_corrected_line_generic_cubic_origin import coo
from solve_descendant_prolongations import add, axpy, echelon, kernel_maps
from sparse_exact_kernel import sparse_eliminate
from frozen_Maxwell_signed_limbs import encode_signed


def invert_columns(columns,nrows):
    rows=[{} for _ in range(nrows)]
    for i,column in enumerate(columns):
        for r,x in column.items():
            rows[int(r)][i]=x
    return rows


class Union:
    def __init__(self,n):
        self.parents=list(range(n))+[n]
        self.ratios=[Q(1)]*(n+1)
        self.sizes=[1]*n+[n+1]
        self.zero=n

    def find(self,k):
        old=self.parents[k]
        if old!=k:
            parent,s=self.find(old)
            self.parents[k]=parent
            self.ratios[k]*=s
        return self.parents[k],self.ratios[k]

    def join(self,k,l,s):
        # x_k = s*x_l. Called only on already reduced, distinct roots.
        assert k!=l and self.parents[k]==k and self.parents[l]==l and s
        if self.sizes[k]>self.sizes[l]:
            k,l,s=l,k,1/s
        self.parents[k],self.ratios[k]=l,s
        self.sizes[l]+=self.sizes[k]

    def simplify(self,row):
        out={}
        for k,v in row.items():
            r,s=self.find(k)
            if r!=self.zero:
                add(out,r,v*s)
        return out


def digest(f):
    h=sha256()
    with f.open('rb') as a:
        while b:=a.read(1<<20):
            h.update(b)
    return h.hexdigest()


def load_compact(src,v):
    a=src.parent/v['compact_file']
    assert digest(a)==v['compact_file_sha256']
    with np.load(a) as f:
        coords=f['coordinate_basis']
        row=f['indices']
        coeff=f['coefficients']
        offsets=f['indptr']
    nr,nc=v['shape']
    assert len(coords)==nc and len(offsets)==nc+1 and int(offsets[-1])==len(row)==len(coeff)
    assert len(row)==v['exact_nonzero_coefficients'] and nr==sum(v['root_target_counts'])
    seq=np.repeat(np.arange(nc,dtype=np.int32),np.diff(offsets).astype(np.int64))
    rows=[{} for _ in range(nr)]
    for r,c,x in zip(row,seq,coeff,strict=True):
        rows[int(r)][int(c)]=int(x)
    return rows,coords,row,seq,coeff


def compact_frame(meta,expressions,free,u,remap,src,out,label):
    _,coords,row,coords_p,coef=src
    nr,nc=len(src[0]),len(coords)
    ready=[]
    for j in range(nc):
        a,b=u.find(j)
        ready.append((remap[a],b) if a!=u.zero else (-1,Q(0)))
    cap=np.zeros(nr,dtype=np.int64)
    np.add.at(cap,row,np.abs(coef.astype(np.int64)))
    largest_norm=int(cap.max(initial=0))
    ns=[]
    offsets=[0]
    ids=[]
    vals=[]
    for f in free:
        a=[(u,expressions[j].get(f,0)*s) for u,(j,s) in enumerate(ready) if j>=0]
        a=[(u,z) for u,z in a if z]
        den=lcm(*(z.denominator for _,z in a))
        g=gcd(*(int(z*den) for _,z in a))
        col={u:int(z*den)//g for u,z in a}
        largest=max(abs(z) for z in col.values())
        if largest*largest_norm<2**62:
            vv=np.zeros(nc,dtype=np.int64)
            p=np.array(list(col),dtype=np.uint32)
            vv[p]=np.array(list(col.values()),dtype=np.int64)
            rr=np.zeros(nr,dtype=np.int64)
            np.add.at(rr,row,coef*vv[coords_p])
            assert not rr.any()
        else:
            # An integer row has l1 bound independent of the fields. Modular
            # zero with product larger than twice that bound is exact zero.
            primes=(1073741783,1073741723,1073741719,1073741717,1073741689,
                    1073741671,1073741663,1073741651,1073741621,1073741567)
            from math import isqrt
            assert all(all(p % d for d in range(3,isqrt(p)+1,2)) for p in primes[:3])
            P=1
            idx=np.array(list(col),dtype=np.uint32)
            for p in primes:
                # CRT only requires pairwise coprime moduli for this zero
                # test, not that every additional modulus be prime.
                assert gcd(P,p)==1
                vv=np.zeros(nc,dtype=np.int64)
                vv[idx]=np.fromiter((c%p for c in col.values()),dtype=np.int64,count=len(col))
                rr=np.zeros(nr,dtype=np.int64)
                np.add.at(rr,row,coef*vv[coords_p])
                assert not (rr%p).any()
                P*=p
                if P>2*largest*largest_norm:
                    break
            assert P>2*largest*largest_norm
        ids.extend(col)
        vals.extend(col.values())
        ns.append(largest)
        offsets.append(len(ids))
    filename='kernel-operands.npz'
    F=out/filename
    np.savez_compressed(F,indptr=np.array(offsets,dtype=np.uint64),
                        indices=np.array(ids,dtype=np.uint32),**encode_signed(vals))
    return dict(compact_kernel_file=filename,compact_kernel_sha256=digest(F),
                compact_kernel_primitive_integer_columns=True,
                largest_kernel_coefficient=max(ns,default=0),nonzero_kernel_coefficients=len(ids))


def exact_stage(src,out,compress_only=False,sparse=False):
    d=json.loads(src.read_text())
    meta={}
    for label,v in d['cases'].items():
        comp=load_compact(src,v) if 'compact_file' in v else None
        n=len(comp[1]) if comp is not None else len(v['coordinate_basis'])
        if not n:
            continue
        rows=comp[0] if comp is not None else invert_columns(v['columns'],sum(v['root_target_counts']))
        u=Union(n)
        pending=rows
        passes=[]
        while True:
            more=[]
            singles=pairs=0
            for row in pending:
                r=u.simplify(row)
                if len(r)==1:
                    u.join(next(iter(r)),u.zero,Q(1))
                    singles+=1
                elif len(r)==2:
                    (k,x),(l,y)=r.items()
                    u.join(k,l,-y/x)
                    pairs+=1
                elif r:
                    more.append(r)
            passes.append(dict(zeros=singles,relations=pairs,rows_remaining=len(more)))
            pending=more
            if not singles and not pairs:
                break
        roots=sorted({u.find(i)[0] for i in range(n)}-{u.zero})
        remap={k:j for j,k in enumerate(roots)}
        reduced=[{remap[k]:x for k,x in r.items()} for r in pending]
        cols=[{} for _ in roots]
        for i,r in enumerate(reduced):
            denom=lcm(*(x.denominator for x in r.values()))
            for k,x in r.items():
                cols[k][i]=int(denom*x)
        R=coo(out/(label+'-reduced.coo'),cols,len(reduced)) if reduced else None
        print(label,'compressed',n,len(roots),len(reduced),flush=True)
        if compress_only:
            meta[label]=dict(raw_rows=len(rows),raw_cols=n,passes=passes,
                             n_remaining=len(roots),coo=R)
            continue
        if sparse:
            rank,free,expressions=sparse_eliminate(reduced,len(roots))
        else:
            piv=echelon(reduced)
            rank=len(piv)
            free,expressions=kernel_maps(piv,len(roots))
        assert len(free)==v['expected_nullity']
        minimal=dict(raw_rows=len(rows),raw_cols=n,passes=passes,n_remaining=len(roots),coo=R,
                     exact_reduced_rank=rank,exact_kernel_dimension=len(free),
                     exact_substitution_checks=len(free)*len(rows))
        if comp is not None:
            meta[label]=dict(minimal,**compact_frame(v,expressions,free,u,remap,comp,out,label))
            print(label,n,len(roots),len(reduced),rank,len(free),flush=True)
            continue
        b=[{} for _ in free]
        free_ix={j:i for i,j in enumerate(free)}
        for i in range(n):
            k,y=u.find(i)
            if k==u.zero:
                continue
            for f,x in expressions[remap[k]].items():
                z=y*x
                b[free_ix[f]][i]=z
        for x in b:
            k=lcm(*(z.denominator for z in x.values()))
            z={j:int(k*v) for j,v in x.items()}
            for row in rows:
                assert not sum(c*z.get(j,0) for j,c in row.items())
        frame=[[[i,x.numerator,x.denominator] for i,x in sorted(q.items())] for q in b]
        meta[label]=dict(minimal,kernel_basis=frame)
        print(label,n,len(roots),len(reduced),rank,len(b),flush=True)
    (out/('compression.json' if compress_only else 'exact-kernel.json')).write_text(json.dumps(dict(
        schema='11d-frozen-Maxwell-top-exact-B5-intertwiners-v1',
        raw_stage_sha256=digest(src),cases=meta),indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('stage',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--compress-only',action='store_true')
    p.add_argument('--sparse',action='store_true')
    a=p.parse_args()
    exact_stage(a.stage,a.out,a.compress_only,a.sparse)
