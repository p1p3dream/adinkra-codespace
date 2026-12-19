#!/usr/bin/env python3
"""Independent exact rank and gauge controls for the ordinary Weyl symbol."""

import argparse
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
import json

N=11
SIGN=(-1,)+(1,)*(N-1)
PAIRS=list(combinations(range(N),2))
METRIC=list(combinations_with_replacement(range(N),2))


def eta(a,b):
    return SIGN[a] if a==b else 0


def emit(p,h):
    def r(a,b,c,d):
        return p[a]*p[c]*h[b][d]-p[b]*p[c]*h[a][d]-p[a]*p[d]*h[b][c]+p[b]*p[d]*h[a][c]
    ric=[[sum(SIGN[a]*r(a,b,a,d) for a in range(N)) for d in range(N)] for b in range(N)]
    trace=sum(SIGN[a]*ric[a][a] for a in range(N))
    s=[[Q(ric[a][b],N-2)-Q(trace*eta(a,b),2*(N-1)*(N-2))
        for b in range(N)] for a in range(N)]
    def w(a,b,c,d):
        return r(a,b,c,d)-(eta(a,c)*s[b][d]+eta(b,d)*s[a][c]
                         -eta(a,d)*s[b][c]-eta(b,c)*s[a][d])
    assert all(sum(SIGN[a]*w(a,b,a,d) for a in range(N))==0
               for b in range(N) for d in range(N))
    return [w(a,b,c,d) for a,b in PAIRS for c,d in PAIRS]


def rank(columns):
    piv={}
    for col in columns:
        row={i:Q(z) for i,z in enumerate(col) if z}
        while row:
            key=min(row)
            v=row[key]
            if key not in piv:
                piv[key]={i:c/v for i,c in row.items()}
                break
            for i,x in piv[key].items():
                row[i]=row.get(i,Q(0))-v*x
                if not row[i]:
                    del row[i]
    return len(piv)


def check(p):
    cols=[]
    for c,d in METRIC:
        h=[[0]*N for _ in range(N)]
        h[c][d]=h[d][c]=1
        cols.append(emit(p,h))
    coeffs=[]
    for j in range(N+1):
        h=[[
            (p[a]*int(b==j)+p[b]*int(a==j)) if j<N else eta(a,b)
            for b in range(N)
        ] for a in range(N)]
        coeffs.append([h[a][b] for a,b in METRIC])
        assert not any(emit(p,h))
    r=rank(cols)
    assert r==54 and rank(coeffs)==12
    return {"p":p,"metric_columns":len(cols),"weyl_rows":len(cols[0]),"rank":r,
            "nullity":len(cols)-r,"literal_gradient_and_scale_rank":12,
            "full_literal_kernel_verified":True}


if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("output")
    o=a.parse_args()
    cases={name:check(p) for name,p in [
        ("timelike",[1]+[0]*10),("spacelike",[0,1]+[0]*9),("null",[1,1]+[0]*9)]}
    with open(o.output,"x") as f:
        json.dump({"schema":"11d-ordinary-weyl-metric-gauge-kernel-rational-fibres-v1",
                   "cases":cases,
                   "scope":"Exact rational checks on the three representatives; the polynomial extension is a separate argument."},
                  f,indent=2)
        f.write("\n")
    print(json.dumps(cases))
