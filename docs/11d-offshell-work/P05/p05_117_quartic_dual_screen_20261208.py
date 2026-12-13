"""Bound the full order-four equivariant obstruction using the dual degree-six Koszul complex."""
from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations, product
from p05_117_vertex_branching_20261208 import dim
from p05_117_secondjet_deletion_20261208 import folded
from p05_117_firstjet_165_deletion_20261208 import wt as spinwt
from functools import lru_cache
from math import comb

V=[(0,)*5]+[tuple(int(j==i)*s for j in range(5)) for i in range(5) for s in (1,-1)]
def sums(tuples):
    return Counter(tuple(map(sum,zip(*t))) if t else (0,)*5 for t in tuples)
def tensor(d,k):
    a=sums(combinations_with_replacement(V,d)); b=sums(combinations(V,k))
    c=Counter()
    for x,n in a.items():
        for y,m in b.items():
            c[tuple(u+v for u,v in zip(x,y))]+=n*m
    return c
rho=(9,7,5,3,1)
weyl=[]
for p in permutations(range(5)):
    sg=(-1)**sum(p[i]>p[j] for i in range(5) for j in range(i+1,5))
    for s in product((-1,1),repeat=5):
        weyl.append((p,s,sg*(-1)**s.count(-1)))
shifts=[(tuple((rho[i]-s[i]*rho[p[i]])//2 for i in range(5)),sg) for p,s,sg in weyl]
def coeff(c,mu):
    return sum(s*c[tuple(x+y for x,y in zip(mu,w))] for w,s in shifts)
def coords(mu):
    return tuple(mu[i]-mu[i+1] for i in range(4))+(2*mu[-1],)
@lru_cache(None)
def exterior(k):return sums(combinations(spinwt,k))
def genuine(k,l,mu):
    e=exterior(k); a=tuple(2*u+r for u,r in zip(mu,rho))
    return sum(sg*e[tuple(s[i]*a[p[i]]-rho[i]-l for i in range(5))] for p,s,sg in weyl)
if __name__=='__main__':
    from fractions import Fraction
    from p05_117_secondjet_deletion_20261208 import base
    def add_exact(E,r):
        v={j:Fraction(x) for j,x in r.items() if x}
        while v:
            j=min(v); x=v[j]
            if j not in E:
                E[j]={k:y/x for k,y in v.items()}; return
            for k,y in E[j].items():
                nv=v.get(k,0)-x*y
                if nv:v[k]=nv
                else:v.pop(k,None)
    base.addrow=add_exact
    c=tensor(4,4); total=0
    small=tensor(3,3);small.subtract(tensor(2,2));small.update(tensor(1,1));small.subtract(tensor(0,0))
    assert sum(small.values())==43680
    small_total=0
    for z in combinations_with_replacement(range(9),5):
        if sum(z)>8:continue
        mu=z[::-1];m=coeff(c,mu)
        if not m:continue
        D=dim(coords(mu));total+=D*m
        A,B,C=[genuine(k,6-k,mu) for k in [5,4,3]]
        r,s=0,0
        if B:
            f,g=[folded(k,6-k,mu) for k in [5,4]]
            assert f[-2]==A and g[-2]==B
            r,s=f[-1],g[-1]
        assert 0<=r+s<=B
        sm=coeff(small,mu);small_total+=D*sm
        print(''.join(map(str,mu)),D,m,sm,A,B,C,r,s,B-r-s,flush=True)
    assert total==comb(14,4)*comb(11,4)
    assert small_total==43680
