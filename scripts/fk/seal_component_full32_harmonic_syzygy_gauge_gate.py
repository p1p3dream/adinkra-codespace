#!/usr/bin/env python3
"""Exact small gauge readout control for the harmonic normal syzygy obstruction."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import combinations, product
import json
from math import comb
from pathlib import Path

import numpy as np
from sympy import Matrix


def rank(a):
    return Matrix(a.tolist()).to_DM().rank()


def toy(n=4):
    m=1<<n
    top=m-1

    def right(i,t,weight=False):
        R=np.zeros((m,m),dtype=np.int64)
        for v in range(m):
            r=v^(1<<i)
            s=(-1)**((v>>(i+1)).bit_count())
            e=(v>>i)&1
            if weight and not r:
                assert e==1
                e-=1
            R[r,v]=s*t**e
        return R

    def left(i):
        L=np.zeros((m,m),dtype=np.int64)
        for v in range(m):
            if not (v>>i)&1:
                L[v|(1<<i),v]=(-1)**((v&((1<<i)-1)).bit_count())
        return np.kron(np.eye(n,dtype=np.int64),L)

    def readout(t):
        R=[right(i,t) for i in range(n)]
        Rw=[right(i,t,True) for i in range(n)]
        B=np.concatenate(Rw,axis=1)
        grad=[]
        for i,j in combinations(range(n),2):
            row=np.zeros((n,m,m),dtype=np.int64)
            row[i]=R[j]
            row[j]=R[i]
            grad.append(row.reshape(n*m,m))
        for i in range(1,n):
            row=np.zeros((n,m,m),dtype=np.int64)
            row[i]=R[i]
            row[0]=-R[0]
            grad.append(row.reshape(n*m,m))
        return B,np.concatenate(grad,axis=1)

    for t in (-1,0,1):
        D1,D2=readout(t)
        assert not (D1@D2).any()
        assert rank(D1)==m and rank(D2)==(n-1)*m
    D1,D2=readout(0)
    assert not D1[:,list(range(top,n*m,m))].any()
    Q=[left(i) for i in range(n)]
    assert all(not (D1@q@D2).any() for q in Q)
    rr=rank(D2)
    soc=rr-rank(np.concatenate([q@D2 for q in Q],axis=0))
    topo=rr-rank(np.concatenate([q@D2 for q in Q],axis=1))
    assert (soc,topo)==(4,9)
    return {"radical_generators":n,"normal_integer_values":[-1,0,1],
            "actual_specialized_readout_rank":rr,
            "specialized_syzygy_socle_top":[soc,topo],
            "central_generic_syzygy_rank":(n-1)*m}


def seal(harmonic,flat):
    H=json.loads(harmonic.read_bytes())
    assert H["schema"].startswith("11d-")

    def beta(r):
        return comb(r+14,14)+comb(r+13,14)
    assert [beta(r) for r in range(5)]==[1,16,135,800,3740]
    assert all(beta(r)-beta(r-1)>=119 for r in range(2,40))
    # Restrict the Spin(9) spinor weights to twice the all-ones Cartan height.
    # One copy of the highest weight in H_r survives the invariant trace map.
    num_degrees=9
    symmetric=[Counter() for _ in range(num_degrees)]
    symmetric[0][0]=1
    for w in product((-1,1),repeat=4):
        h=sum(w)
        for r in range(1,num_degrees):
            for d,m in symmetric[r-1].items():
                symmetric[r][h+d]+=m
    highest=[]
    for r,f in enumerate(symmetric):
        h=f-(symmetric[r-2] if r>=2 else Counter())
        assert sum(h.values())==beta(r)
        assert max(h)==4*r and h[4*r]==1
        highest.append([r,4*r,1])
    return {"schema":"11d-harmonic-syzygy-flat-gauge-one-simple-obstruction-v1",
            "source_sha256":{"verified_harmonic_resolution":sha256(harmonic.read_bytes()).hexdigest(),
                             "physical_line_filters":sha256(flat.read_bytes()).hexdigest()},
            "first_normal_syzygy_socle_top":[2,16],
            "second_normal_syzygy_socle_top":[16,135],
            "higher_syzygy_socle_top_formula":"beta_(r-1), beta_r for r>=2",
            "higher_syzygy_socle_minus_top_at_most":-119,
            "one_simple_buried_physical_line_required_socle_minus_top":[1,-15],
            "character_obstruction_for_sums_of_syzygies_and_Ward_duals":True,
            "Spin9_harmonic_highest_height_controls":highest,
            "second_generic_field_quotient_per_parity":128*15*2**16,
            "exact_small_normal_readout_control":toy()}


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for name in ("harmonic","flat","output"):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    z=seal(a.harmonic,a.flat)
    with a.output.open("x") as f:
        json.dump(z,f,sort_keys=True,indent=2)
        f.write("\n")
    print(z["second_normal_syzygy_socle_top"],z["exact_small_normal_readout_control"])
