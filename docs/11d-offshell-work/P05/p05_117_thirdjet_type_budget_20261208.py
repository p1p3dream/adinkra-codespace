"""Necessary tensor channels at cubic momentum order, not obstruction ranks."""
from collections import Counter
from itertools import combinations, combinations_with_replacement, product, permutations
from p05_117_vertex_branching_20261208 import dim

zero=(0,)*5
weights=[zero]+[tuple(s*int(j==i) for j in range(5)) for i in range(5) for s in (1,-1)]
def char(d,k):
    out=Counter()
    for a in combinations_with_replacement(weights,d):
        for b in combinations(weights,k):
            out[tuple(map(sum,zip(*(a+b))))]+=1
    return out

chi=char(2,3)
chi.subtract(char(1,2))
chi.update(char(0,1))
rho=(9,7,5,3,1)
weyl=[]
for p in permutations(range(5)):
    sign=(-1)**sum(p[i]>p[j] for i in range(5) for j in range(i+1,5))
    for s in product((-1,1),repeat=5):
        weyl.append((tuple((rho[i]-s[i]*rho[p[i]])//2 for i in range(5)),sign*(-1)**s.count(-1)))
out={}
for a in combinations_with_replacement(range(6),5):
    mu=a[::-1]
    if sum(mu)>5:continue
    m=sum(s*chi[tuple(x+y for x,y in zip(mu,w))] for w,s in weyl)
    if m:
        labels=tuple(mu[i]-mu[i+1] for i in range(4))+(2*mu[-1],)
        out[mu]=(m,dim(labels))
assert all(m==1 for m,_ in out.values())
assert sum(m*d for m,d in out.values())==sum(chi.values())==10296
print(out)
