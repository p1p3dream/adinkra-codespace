"""Exact Spin(9) singlet counts after extracting the active Clifford simple."""
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import prod
import json

# Balanced positional encoding; all component magnitudes below 64.
def enc(a): return sum(x*128**i for i,x in enumerate(a))
def tensor(a,b):
    c=Counter()
    for x,m in a.items():
        for y,n in b.items(): c[x+y]+=m*n
    return c

def power(weights,k,exterior=False):
    f=combinations if exterior else combinations_with_replacement
    return Counter(map(sum,f(weights,k)))

U=[enc(a) for a in product((1,-1),repeat=4)]
V=[0]+[enc(tuple(s*(i==j) for i in range(4))) for s in (2,-2) for j in range(4)]
positive=[a for a in product((1,-1),repeat=4) if a[0]==1]
base=enc(tuple(-sum(a[j] for a in positive)//2 for j in range(4)))
spin=Counter({base:1})
for a in positive: spin=tensor(spin,Counter([0,enc(a)]))
rho=(7,5,3,1)
weyl=[]
for p in permutations(rho):
    s=(-1)**sum(p[i]<p[j] for i,j in combinations(range(4),2))
    for signs in product((1,-1),repeat=4):
        weyl.append((enc(rho)-enc(tuple(a*b for a,b in zip(signs,p))),s*prod(signs)))
assert sum(spin.values())==256

@cache
def symU(k): return power(U,k)
@cache
def symV(k): return power(V,k)
@cache
def rem(r): return tensor(spin,power(U,3-r,True))
@cache
def wr(r,h): return tensor(rem(r),symV(h))

def mult(char,nu):
    return sum(s*char.get(enc(nu)+t,0) for t,s in weyl)

def dimB4(nu):
    t=[a+b for a,b in zip(nu,rho)]
    z=prod(Fraction(x,y) for x,y in zip(t,rho))*prod(
        Fraction(t[i]**2-t[j]**2,rho[i]**2-rho[j]**2) for i,j in combinations(range(4),2))
    assert z.denominator==1
    return int(z)

# Each 11-vector or two-form weight is (boost weight, compact weight).
vec=[(2,0),(-2,0)]+[(0,x) for x in V]
numer=[(0,0,0,1)]+[(2,b,x,-1) for b,x in vec]+[(4,b,x,1) for b,x in vec]+[
    (4,b+c,x+y,1) for (b,x),(c,y) in combinations(vec,2)]

@cache
def splitfree(a,r): return tensor(symU(a),symU(r))

def grav(j,r):
    out=Counter()
    for deg,b,x,sgn in numer:
        dr=(deg-b)//2
        a=j-r-(deg-dr); rr=r-dr
        if min(a,rr)<0: continue
        for y,n in splitfree(a,rr).items(): out[x+y]+=sgn*n
    assert min(out.values())>=0
    return +out

def sing(a,b):
    return sum(s*sum(n*b.get(t-x,0) for x,n in a.items()) for t,s in weyl)

results={}
for j in (1,2,3,4):
    ca=[];gr=[];dims=[]
    for r in range(min(j,3)+1):
        val=dim=0
        for i in range(r+1):
            nu=tuple(j+2*(k<i) for k in range(4))
            val+=(-1)**i*mult(wr(r,r-i),nu)
            dim+=(-1)**i*dimB4(nu)*sum(symV(r-i).values())
        ca.append(val);dims.append(dim)
        gr.append(sing(grav(j,r),rem(r)))
    results[j]={'cartan_raw_lambda_dims':dims,'cartan_invariants_by_radical_lambda_degree':ca,
                'gravitational_invariants_by_radical_lambda_degree':gr,
                'cartan_total':sum(ca),'gravitational_total':sum(gr)}
assert results[3]['cartan_raw_lambda_dims']==[672,1440,1440,672]
assert sum(sum(grav(3,r).values()) for r in range(4))==5632
print(json.dumps(results,indent=2))
