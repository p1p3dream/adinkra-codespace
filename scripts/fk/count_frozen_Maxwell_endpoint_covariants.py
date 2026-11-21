#!/usr/bin/env python3
"""Count the first globally eligible Maxwell H19 covariants without Λ13 expansion."""

import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations_with_replacement
from math import comb
import json
from pathlib import Path

from count_frozen_Maxwell_top_packet import SPIN,VECTOR,WEYL_GENERATOR,exterior,multiplicity,plus,tensor
from stage_frozen_Maxwell_weighted_rows import halves,minus


def sym(n):
    X=Counter()
    for ix in combinations_with_replacement(VECTOR,n):
        X[tuple(map(sum,zip(*ix,strict=True)))]+=1
    return X


def run(out):
    sh=halves(SPIN,13)
    Harmonic6=sym(6)-sym(4)
    assert sum(Harmonic6.values())==comb(16,6)-comb(14,4)
    deltas=[tuple(2 if i==j else -2 if i==j+1 else 0 for i in range(5)) for j in range(5)]
    W=tensor(Harmonic6,exterior(VECTOR,4))
    H=tensor(Counter(VECTOR),Counter(SPIN))-Counter(SPIN)
    @lru_cache(None)
    def ex(w):
        k,r=divmod(13+w[0],2)
        if r or k<0 or k>13:return 0
        a,b=sh[0][k],sh[1][13-k]
        inv=tuple(-z for z in w)
        return sum(len(x)*len(b.get(minus(inv,v),())) for v,x in a.items())
    class ShellFrame:
        @lru_cache(None)
        def __getitem__(self,wt):
            return sum(n*ex(minus(wt,v)) for v,n in H.items())
    X=ShellFrame()
    types=[]
    for w in sorted(W):
        if min(w)<0 or tuple(sorted(w,reverse=True))!=w:
            continue
        n=multiplicity(W,w)
        if n:
            h=multiplicity(X,w)
            types.append(dict(highest_weight_doubled=w,external_multiplicity=n,
                    frame_H19_covariant_multiplicity=h,
                    source_highest_weight_columns=X[w],
                    raising_rows_by_simple_root=[X[plus(w,d)] for d in deltas]))
            print(w,n,h,X[w],flush=True)
    assert len(types)==4 and all(v['external_multiplicity']==1 for v in types)
    top=[2,2,2,-10,0]
    w0=tuple(sorted(map(abs,top),reverse=True))
    assert w0==tuple(types[0]['highest_weight_doubled'])
    r=dict(schema='11d-Maxwell-H19-p6-endpoint-covariant-inventory-v1',
           exact_shell_momentum_degree=6,frame_exterior_degree=19,
           special_open_pair_input_weight_doubled=top,dominant_Weyl_conjugate_is_first_type=w0,
           receiver_maps=sum(v['frame_H19_covariant_multiplicity'] for v in types),
           types=types,scope='Exact character multiplicities only. The first type contains the open-pair extremal weight, but the physical endpoint has not been tested on its highest kernel.')
    out.write_text(json.dumps(r,indent=2,sort_keys=True)+'\n')
    print(r['receiver_maps'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    z=p.parse_args()
    run(z.out)
