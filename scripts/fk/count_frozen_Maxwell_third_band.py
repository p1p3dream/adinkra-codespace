#!/usr/bin/env python3
"""Exact recoupled character inventory for the degree-29 descendant."""

import argparse
from collections import Counter
from itertools import combinations_with_replacement
import json
from pathlib import Path

from count_frozen_Maxwell_top_packet import SPIN, VECTOR, ZERO, exterior, multiplicity, plus, tensor


def ext_dp(k):
    row=[Counter({ZERO:1})]+[Counter() for _ in range(k)]
    for s in SPIN:
        for j in range(k,0,-1):
            for a,n in row[j-1].items():
                row[j][plus(a,s)]+=n
    return row[k]


def run(out):
    V=Counter(VECTOR)
    H=tensor(V,Counter(SPIN))-Counter(SPIN)
    M3=Counter(plus(plus(a,b),c) for a,b,c in combinations_with_replacement(VECTOR,3))-V
    assert sum(M3.values())==275
    W=tensor(M3,exterior(VECTOR,4))
    types={}
    for x in sorted(W):
        if min(x)<0 or tuple(sorted(x,reverse=True))!=x:
            continue
        m=multiplicity(W,x)
        if m:
            types[x]=m
    S=ext_dp(6)
    T=tensor(ext_dp(7),H)
    rows=[]
    fcount=scount=0
    for k,n in types.items():
        a,b=multiplicity(T,k),multiplicity(S,k)
        fcount+=n*a
        scount+=n*b
        rows.append(dict(highest_weight_doubled=k,multiplicity_in_R3_tensor_generator=n,
                         frame_intertwiners=a,scale_intertwiners=b,
                         frame_highest_weight_block_columns=T[k],scale_highest_weight_block_columns=S[k]))
    out.write_text(json.dumps(dict(schema='11d-frozen-Maxwell-third-Weyl-bands-inventory-v1',
        polynomial_degree=3,frame_exterior_degree=25,scale_exterior_degree=26,
        frame_new_intertwiners=fcount,scale_new_intertwiners=scount,
        total_covariant_inputs=71+fcount+scount,types=rows,
        scope='Input inventory for the next R26, G28 and degree29 Rarita and unchanged descendant calculation.'),
        indent=2,sort_keys=True)+'\n')
    print(fcount,scount,71+fcount+scount,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    run(a.out)
