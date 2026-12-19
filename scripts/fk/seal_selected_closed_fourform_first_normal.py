#!/usr/bin/env python3
"""Exact first-normal lift or obstruction from complete integer Hermitian Grams."""
import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path


def sha(f):
    return sha256(f.read_bytes()).hexdigest()


def rref(rows):
    a=[list(map(Q,r)) for r in rows]
    piv=[]
    for j in range(len(a[0])):
        k=len(piv)
        i=next((i for i in range(k,len(a)) if a[i][j]),None)
        if i is None:continue
        a[k],a[i]=a[i],a[k]
        z=a[k][j];a[k]=[v/z for v in a[k]]
        for i in range(len(a)):
            if i==k or not a[i][j]:continue
            z=a[i][j];a[i]=[x-z*y for x,y in zip(a[i],a[k],strict=True)]
        piv.append(j)
    return a,piv


def solve(root):
    d=json.loads((root/'stage.json').read_text())
    for f,h in d['outputs'].items():assert sha(root/f)==h
    a=json.loads((root/'exact-stream-gram.json').read_text())
    assert {x['channel'] for x in a}=={0,1,4}
    assert all(x['nonzero_residuals'][0]==0 for x in a)
    g={}
    for x in a:
        G=[[int(r) for r,i in row] for row in x['gram']]
        assert all(int(i)==0 for row in x['gram'] for r,i in row)
        assert all(G[j][k]==G[k][j] for j in range(5) for k in range(5))
        g[x['channel']]=G
    pairs={}
    for S in ((0,),(1,),(4,),(0,1),(0,4),(1,4)):
        G=[[sum(g[s][i][j] for s in S) for j in range(5)] for i in range(5)]
        M,P=rref(G); _,pp=rref([v[1:] for v in G[1:]])
        n,r=len(P),len(pp)
        X=None
        if n==r:
            O,pp=rref([v[1:]+[-v[0]] for v in G[1:]])
            assert all(i<4 for i in pp)
            x=[Q(0)]*4
            for k,j in enumerate(pp):x[j]=O[k][-1]
            z=[Q(1),*x]
            assert all(sum(v*s for v,s in zip(row,z,strict=True))==0 for row in G)
            assert sum(x*y*z0 for row,x in zip(G,z,strict=True) for y,z0 in zip(row,z,strict=True))==0
            X=list(map(str,x))
        pairs['-'.join(map(str,S))]=dict(correction_rank=r,augmented_rank=n,exact_correction=X)
    assert pairs['4']['exact_correction']==['-2','0','1','3/2']
    assert pairs['0']['exact_correction']==['0','1/18','0','0']
    assert all(pairs[k]['correction_rank']+1==pairs[k]['augmented_rank'] for k in ('1','0-1','0-4','1-4'))
    o=dict(schema='11d-Bianchi-closed-selected-physical-fourform-first-normal-v1',
           physical_input_scale=d['exact_common_physical_scale'],trial_order=d['labels'][2:],
           stage_sha256=sha(root/'stage.json'),gram_sha256=sha(root/'exact-stream-gram.json'),
           retained_channel_checks=pairs,
           scope='First normal derivative of the authenticated physical invariant column; completeness uses the boost grading and Spin(9) invariant tensor count in the companion proof.')
    (root/'first-normal-verdict.json').write_text(json.dumps(o,sort_keys=True,indent=2)+'\n')
    print(pairs)


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('root',type=Path)
    solve(a.parse_args().root)
