"""Polarized Haar two-frame kernel, independent of the physical cofactor circuit.

For a Haar orthonormal 2-frame X,Y in R^d this returns E[(a.X)^m(b.Y)^n]
as a dictionary with monomials (a.a)^i (b.b)^j (a.b)^k. Polarize a,b for
distinct insertions. The coefficients group all pairings of the same type.
"""
from fractions import Fraction as Q
from math import comb, factorial, prod

def normalizer(d,k):
    return prod(d+2*j for j in range(k))

def pairs(n):
    assert n>=0 and n%2==0
    return prod(range(1,n,2))

def frame(m,n,d=9):
    if min(m,n)<0 or d<3: raise ValueError("invalid degrees or dimension")
    if m%2 or n%2:return {}
    out={}
    pre=Q(pairs(n),normalizer(d-1,n//2))
    for j in range(n//2+1):
        c=pre*Q((-1)**j*comb(n//2,j),normalizer(d,m//2+j))
        for k in range(0,min(m,2*j)+1,2):
            term=comb(m,k)*comb(2*j,k)*factorial(k)*pairs(m-k)*pairs(2*j-k)
            key=((m-k)//2,(n-k)//2,k)
            out[key]=out.get(key,0)+term*c
    return {key:c for key,c in out.items() if c}

if __name__=='__main__':
    assert frame(2,2)=={(1,1,0):Q(10,792),(0,0,2):Q(-2,792)}
    for m in range(13):
        for n in range(13):
            r=frame(m,n)
            assert r=={(j,i,k):c for (i,j,k),c in frame(n,m).items()}
            if m%2 or n%2: assert not r;continue
            # Same direction for a,b: entries from one row of an orthogonal matrix.
            assert sum(r.values())==Q(pairs(m)*pairs(n),normalizer(9,(m+n)//2))
    print("169 bidegrees: frame exchange and same-axis sphere moments verified")
