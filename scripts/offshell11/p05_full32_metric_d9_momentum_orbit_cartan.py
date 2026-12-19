#!/usr/bin/env python3
"""Reusable exact projection of compact-equivariant coefficient test tensors."""
from collections import Counter
import json

import p05_full32_metric_d9_momentum_orbits as O
import p05_full32_metric_top_chart as T
import p05_full32_nonminimal_metric_filtration_characters as C
from p05_full32_metric_d9_momentum_d2_stabilizer import basis, div_exact, matmul
import numpy as np

A,W=O.A,O.W


def evaluator():
    g,c=A.literal_clifford()
    tor,X,dual=basis(g)
    e=np.eye(32,dtype=np.int64)
    a=(e[:,16],e[:,18])
    for L,val in zip((tor[0]+tor[1],tor[0]-tor[2],tor[3]),((0,0),(0,0),(0,-1)),strict=True):
        q,s=matmul((L,np.zeros_like(L)),a)
        assert np.array_equal(q,val[0]*a[0]-val[1]*a[1])
        assert np.array_equal(s,val[1]*a[0]+val[0]*a[1])
    G,H=div_exact(dual,4)
    def arg(j,b):
        return {1<<i:(int(x),int(y)) for i,(x,y) in enumerate(
                 zip(G[16*b:16*b+16,j],H[16*b:16*b+16,j])) if x or y}
    def weight(m):
        return tuple(sum(T.WGT[j][k] for j in W.word(m)) for k in range(3))
    def raw(word,v=20):
        rad={0:W.ONE};act={0:W.ONE}
        for j in word[:6]:rad=W.wedge(rad,arg(j,0))
        for j in word[6:]:act=W.wedge(act,arg(j,1))
        out={}
        for m,x in rad.items():
            z=weight(m)
            for n,y in act.items():
                b=weight(n)
                for bit,c in arg(v,1).items():
                    k=bit.bit_length()-1
                    if tuple(p+q+r for p,q,r in zip(z,b,T.WGT[k]))==(0,0,3):
                        out[m,n,k]=W.mul(x,W.mul(y,c))
        return out
    return raw


def width():
    S=C.spin(4)
    rep=Counter(S)
    r3=C.subtract(C.symmetric(S,3),rep)
    r4=C.subtract(C.symmetric(S,4),C.symmetric(S,2))
    r5=C.subtract(C.symmetric(S,5),C.symmetric(S,3))
    rad=C.exterior(S,6)
    p=C.mul(rad,C.tensor(r3,C.tensor(rep,C.exterior2_character(S))),6)
    q=C.mul(rad,C.tensor(r4,C.tensor(rep,rep)),6)
    t=C.mul(rad,C.tensor(r5,rep),6)
    z=(0,)*4
    source,image0,target=[C.mult(s,z) for s in (p,q,t)]
    assert (sum(r3.values()),source,image0-target)==(800,128,42)
    return dict(active_cubics_mod_quadric=800,compact_joint_upper=source,top_closed_width=image0-target,
                top_fibre_image_upper=source-(image0-target))


def main():
    read=evaluator()
    first=O.CONTROL+(17,19)
    a,b=read(first),read(A.BETA)
    assert len(a)==64 and a=={k:W.mul(W.II,z) for k,z in b.items()}
    d=[O.CONTROL+t for t in ((17,19),(20,22),(24,26))]
    print(json.dumps(dict(new_live_representatives=d,first_relation='new[0]=i*beta',
                         equal_exact_projected_terms=len(a),
                         projection_sizes=[len(read(q)) for q in d],
                         torus_weight=[0,0,3],spectator=20,widths=width()),sort_keys=True,indent=2))


if __name__=='__main__':
    main()
