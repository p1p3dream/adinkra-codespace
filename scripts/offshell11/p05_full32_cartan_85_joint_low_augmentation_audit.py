#!/usr/bin/env python3
"""Independent exact reduction of the already committed low Laurent rows."""
from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import json

def rank(m):
    a=[v.copy() for v in m]
    k=0
    for j in range(len(a[0])):
        t=next((i for i in range(k,len(a)) if a[i][j]),None)
        if t is None:
            continue
        a[k],a[t]=a[t],a[k]
        p=a[k][j]
        a[k]=[x/p for x in a[k]]
        for i in range(k+1,len(a)):
            x=a[i][j]
            if x:
                a[i]=[b-x*c for b,c in zip(a[i],a[k])]
        k+=1
        if k==len(a):
            break
    return k

def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('receipt',type=Path)
    a=ap.parse_args()
    raw=a.receipt.read_bytes()
    j=json.loads(raw)
    ix=list(map(tuple,j['column_ids']))
    assert len(ix)==len(set(ix))==125
    rows=[]
    for z in j['rows']:
        left={tuple(k):F(v) for k,v in z['nonzero_left']}
        assert len(left)==len(z['nonzero_left'])
        absent=set(map(tuple,z['absent_by_proved_degree']))
        assert not absent&left.keys() and absent<=set(ix)
        assert z['evaluated_left_columns']==125-len(absent)
        n,r,*_=z['target_coordinate']
        assert n==3
        want={k for k in ix if k[0]!='pole' and (k[0]!=5 or not r-1<=k[1]<=r+2)}
        assert want==absent
        rows.append([left.get(k,F(0)) for k in ix]+[F(z['target'])])
    r,s=rank([u[:-1] for u in rows]),rank(rows)
    v=j['linear_comparison']
    assert (r,s)==(v['rank'],v['augmented_rank'])
    part=v['particular']
    ker=v['homogeneous_kernel_sparse']
    offsets={k:n for n,k in enumerate(ix)}
    assert len(ker)==125-r
    for gen in ker:
        z=[F(0)]*125
        for k,c in gen:
            z[offsets[tuple(k)]]=F(c)
        assert all(not sum(x*y for x,y in zip(a,z)) for a in rows)
    if part is not None:
        z=list(map(F,part))
        assert len(z)==125
        assert all(sum(x*y for x,y in zip(a,z))==a[-1] for a in rows)
    for k,v in j['basis_checkpoints'].items():
        assert sha256(a.receipt.with_name(v['file']).read_bytes()).hexdigest()==v['sha256']
    print(json.dumps(dict(schema='p05-cartan-85-low-exact-checkpoint-audit-v1',
            receipt=sha256(raw).hexdigest(),rows=len(rows),columns=125,
            rank=r,augmented_rank=s,affine_kernel_dimension=125-r,
            every_row_substitution_checked=part is not None,
            every_stored_kernel_vector_checked=True,
            verified_basis_file_hashes=len(j['basis_checkpoints']),
            no_physical_read_replayed=True),indent=2,sort_keys=True))

if __name__=='__main__':
    main()
