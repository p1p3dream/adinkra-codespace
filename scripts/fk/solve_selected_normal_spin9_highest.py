#!/usr/bin/env python3
"""Exact sparse highest-weight solves for all Spin(9) normal carrier frames."""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations
from math import lcm
from pathlib import Path
from hashlib import sha256
import json

import numpy as np

from stage_selected_normal_spin9_frames import plus,neg,add,exterior_step
from sparse_exact_kernel import sparse_eliminate


def decode(D,key):
    return [[[{int(j):Q(a,b) for j,a,b in col} for col in mode] for mode in both]
            for both in D[key]]


def highest(r,k,hweights,sweights,sr,hr):
    t=tuple(2 if i<k else 0 for i in range(4))
    by=defaultdict(list)
    for j,w in enumerate(hweights):by[w].append(j)
    src=[]
    for xs in combinations(range(16),r):
        w=tuple(t[i]-sum(sweights[x][i] for x in xs) for i in range(4))
        m=sum(1<<s for s in xs)
        src.extend((m,h) for h in by.get(w,()))
    assert len(src)==len(set(src))
    A=defaultdict(dict)
    for q,(m,h) in enumerate(src):
        for e,(S,H) in enumerate(zip(sr,hr,strict=True)):
            for n,c in exterior_step(m,S[0]):add(A[e,n,h],q,c)
            for j,c in H[0][h].items():add(A[e,m,j],q,c)
    rows=[c for _,c in sorted(A.items()) if c]
    rank,fs,data=sparse_eliminate(rows,len(src))
    B=[[] for _ in fs]
    by={k:j for j,k in enumerate(fs)}
    for (m,h),v in zip(src,data,strict=True):
        for u,x in v.items():
            B[by[u]].append([m,h,int(x.numerator),int(x.denominator)])
    for row in rows:
        t={}
        for j,z in row.items():
            for u,v in data[j].items():add(t,u,z*v)
        assert not t
    return dict(radical=r,transverse_form_degree=k,columns=len(src),rows=len(rows),rank=rank,
                kernel=B,max_coefficient_bits=max((abs(a).bit_length() for col in B for m,h,a,d in col),default=0))


def run(root,expected):
    f=root/'literal-bases.json'
    D=json.loads(f.read_text()); check=json.loads(expected.read_text())
    z=root/'normal-bases.npz'
    assert D['bases_sha256']==sha256(z.read_bytes()).hexdigest()
    A=np.load(z); hw=[tuple(map(int,w)) for w in A['hw']];sw=[tuple(map(int,w)) for w in A['sw']]
    sr,hr=(decode(D,k) for k in ('radical','active'))
    o=root/'highest';o.mkdir(exist_ok=True)
    for row in check['rows']:
        for k,s,tag in ((3,'transverse','T'),(2,'longitudinal','L')):
            r=row[s+'_radical_degree'];n=row['unknown_'+s]; j=row['normal_degree']
            if not n:continue
            x=highest(r,k,hw,sw,sr,hr)
            x['normal_degree']=j;x['highest_multiplicity']=n
            assert len(x['kernel'])==n
            f0=o/f'{tag}{j}.json';f0.write_text(json.dumps(x,sort_keys=True,separators=(',',':'))+'\n')
            print(tag,j,r,{k:v for k,v in x.items() if k!='kernel'},flush=True)


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('root','expected'):a.add_argument(k,type=Path)
    run(**vars(a.parse_args()))
