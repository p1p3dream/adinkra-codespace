"""Are the five-dimensional first-order maps on bosonic waves unique modulo spinor gauge?"""
from itertools import combinations,product
import json
import numpy as np
from sympy import Matrix, ilcm
from p05_six_full_signed_clifford_embedding import echelon

N=5
P=1009
idx=[list(combinations(range(N),r)) for r in range(4)]
unit=np.eye(N,dtype=np.int64)

def wedge(p,r):
    rows,cols=idx[r+1],idx[r]; W=np.zeros((len(rows),len(cols)),dtype=np.int64)
    for i,row in enumerate(rows):
        for a,j in enumerate(row): W[i,cols.index(row[:a]+row[a+1:])]=(-1)**a*p[j]
    return W

def form_waves(p,r):
    # Screen chosen transverse in space: e0 slot zero, spatial dot(p,w)=0.
    space=Matrix([list(map(int,p[1:]))]).nullspace()
    screen=[np.array([0]+[int(x*ilcm(*(y.q for y in v))) for x in v],dtype=np.int64) for v in space]
    assert len(screen)==3 and Matrix(np.asarray(screen)).rank()==3 and all(p@v==0 for v in screen)
    if r==0:return np.ones((1,1),dtype=np.int64)
    if r==1:return np.column_stack(screen)
    return np.column_stack([wedge(a,1)@b for a,b in combinations(screen,2)])

def cases():
    # Gauge condition at all pure and pair-sum covectors (no shell restriction).
    gauge=list(unit)+[a+s*b for a,b in combinations(unit,2) for s in (1,-1)]+[a+b+c for a,b,c in combinations(unit,3)]
    # Include future/past directions via spatial signs; only future cone necessary.
    wave=[unit[0]+a*unit[i] for i in range(1,5) for a in (-1,1)]
    wave += [5*unit[0]+a*3*unit[i]+b*4*unit[j] for i,j in combinations(range(1,5),2)
             for a,b in product((-1,1),repeat=2)]
    return gauge,wave

def test(r,q,gauge,wave,d):
    n=len(idx[r]); m=5 if q else 1
    unknowns=(5 if d else 1)*n*m; trivial=n if q and d else 0
    pivbasis=np.zeros((0,unknowns),dtype=np.int64); gauges_rank=0
    for k,ps in enumerate((gauge,wave)):
        if k==1:gauges_rank=len(pivbasis)
        for p in ps:
            if not k and not r:continue
            U=wedge(p,r-1) if not k else form_waves(p,r)
            # Test p wedge Delta(p)u = 0 (pure output gradient) or Delta(p)u = 0.
            V=wedge(p,1) if q else np.ones((1,1),dtype=np.int64)
            M=np.kron(V,np.kron(p if d else [1],U.T))
            A,piv=echelon(np.vstack((pivbasis,M)),P)
            pivbasis=A[:len(piv)]
            if len(piv)==unknowns-trivial:break
    assert unknowns-len(pivbasis)==trivial
    return dict(momentum_degree=d,source_degree=r,target_degree=q,unknowns=unknowns,
                rank_after_gauge_tests=gauges_rank,total_rank=len(pivbasis),
                nullity_upper=unknowns-len(pivbasis),manifest_gradient_dim=trivial)

if __name__=='__main__':
    g,w=cases(); checks=[test(r,q,g,w,d) for d in (0,1) for r in (0,1,2) for q in (0,1)]
    print(json.dumps(dict(schema='p05-first-order-5d-wave-rigidity-v1',prime=P,
        gauge_covectors_available=len(g),null_covectors_available=len(w),cases=checks),indent=2))
