from itertools import product, permutations
from collections import Counter
n=5
spin=list(product((-1,1),repeat=n))
zero=(0,)*n
rho=tuple(2*(n-i)-1 for i in range(n))
def add(a,b): return tuple(x+y for x,y in zip(a,b))
ext=[Counter() for _ in range(11)]
ext[0][zero] = 1
for w in spin:
    for i in range(10,0,-1):
        for k,c in ext[i-1].items():
            ext[i][add(k,w)]+=c
def mult(j,i,wt):
    lam=add((j,)*n,rho)
    mu=add(tuple(2*x for x in wt),rho)
    ans=0
    for perm in permutations(range(n)):
        par=(-1)**sum(perm[a]>perm[b] for a in range(n) for b in range(a+1,n))
        for signs in spin:
            off=tuple(signs[a]*mu[perm[a]]-lam[a] for a in range(n))
            det=par
            for s in signs: det*=s
            ans+=det*ext[i][off]
    assert ans>=0
    return ans
for total,W in [(8,[(1,1,1,1,0)]),(10,[(1,1,1,0,0),(1,1,1,1,1),(2,1,1,1,0)])]:
    for wt in W:
        dims=[mult(j,total-j,wt) for j in range(total+1)]
        print(total,wt,dims, sum((-1)**j*c for j,c in enumerate(dims)))
