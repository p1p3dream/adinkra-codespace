from collections import Counter
from itertools import combinations, permutations, product
from math import prod

def add(x,y): return tuple(i+j for i,j in zip(x,y))
def conv(x,y):
    z=Counter()
    for a,c in x.items():
        for b,d in y.items(): z[add(a,b)]+=c*d
    return z

def perm_sign(p):
    return (-1)**sum(a>b for i,a in enumerate(p) for b in p[i+1:])

def bdim(l):
    rho=[7,5,3,1]
    a=[x+y for x,y in zip(l,rho)]
    n=prod(a)*prod(a[i]**2-a[j]**2 for i,j in combinations(range(4),2))
    d=prod(rho)*prod(rho[i]**2-rho[j]**2 for i,j in combinations(range(4),2))
    assert n%d==0
    return n//d

zero=(0,)*4
vec=[zero]+[tuple(2*s if j==i else 0 for j in range(4)) for i in range(4) for s in (-1,1)]
spin=Counter(product((-1,1),repeat=4))
alt2=Counter(add(x,y) for x,y in combinations(vec,2))
rs=conv(Counter(vec),spin)-spin
mult=conv(alt2,spin)-spin
assert all(c>=0 for c in mult.values())
assert sum(rs.values())==bdim((3,1,1,1))==128
assert sum(mult.values())==560==128+bdim((3,3,1,1))

both=Counter({w:2*c for w,c in conv(rs,mult).items()})
rho=(3,1,-1,-3)  # doubled A3 rho
dim=sum(perm_sign(p)*both[tuple(rho[i]-rho[p[i]] for i in range(4))]
        for p in permutations(range(4)))
assert dim > 0
print('GL4 weight-zero torus after active removal:', both[zero])
print('GL4 invariant reference bank after active removal:', dim)
q=conv(rs,rs)
end=sum(perm_sign(p)*q[tuple(rho[i]-rho[p[i]] for i in range(4))]
        for p in permutations(range(4)))
print('End_GL4(128):',end)
