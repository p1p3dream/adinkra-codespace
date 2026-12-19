"""Reconstruct and check characteristic-zero left annihilators of real Cartan blocks."""
from ctypes import CDLL,c_long,c_ulong,c_void_p
from fractions import Fraction
from math import gcd,isqrt,lcm

import numpy as np

PRIMES=(1073741783,1073741723,1073741719,1000000007,998244353,2147483647)


def rational_lift(a,p):
    B=isqrt(p//2)
    r,s=p,a
    t,u=0,1
    while s>B:
        q=r//s
        r,s=s,r-q*s
        t,u=u,t-q*u
    if not u or abs(u)>B or gcd(s,u)!=1 or (s-a*u)%p:
        return None
    return Fraction(s,u)


def reduce_columns(A):
    C=np.array(A,dtype=np.int64,copy=True,order='C')
    g=np.gcd.reduce(C,axis=0)
    g[g==0]=1
    assert np.all(C%g==0)
    C//=g
    return C


def verify_integer_annihilator(A,rows,free):
    C=reduce_columns(A)
    h=len(rows)
    assert len(free)==len(set(free)) and len(free)==h
    assert all(len(v)==C.shape[0] for v in rows)
    assert all(v[j]!=0 if i==k else v[j]==0 for i,v in enumerate(rows)
               for k,j in enumerate(free))
    if not h:return
    cap=max(sum(abs(t) for t in v) for v in rows)*max(1,int(np.abs(C).max()))
    if cap<2**53:
        assert not np.any(np.asarray(rows,dtype=np.float64)@C.astype(np.float64))
    elif cap<2**63:
        assert not np.any(np.asarray(rows,dtype=np.int64)@C)
    else:
        for v in rows:
            R=[0]*C.shape[1]
            for a,c in zip(v,C.tolist(),strict=True):
                if a:R=[x+a*y for x,y in zip(R,c,strict=True)]
            assert not any(R)


def recover(A,library):
    C=reduce_columns(A)
    m,n=C.shape
    f=CDLL(str(library)).fk_timelike_modular_left_null
    f.argtypes=(c_void_p,c_long,c_long,c_ulong,c_void_p,c_void_p,c_long)
    f.restype=c_long
    fixed=None
    mod=1
    partial=None
    used=[]
    for p in PRIMES:
        E=np.empty(m,dtype=np.int64)
        R=np.empty((m,m),dtype=np.uint32)
        k=f(C.ctypes.data,m,n,p,E.ctypes.data,R.ctypes.data,m)
        assert 0<=k<=m
        free=E[:k].tolist()
        if fixed is None:
            fixed=free
            partial=R[:k].tolist()
            mod=p
        elif free==fixed:
            q=pow(mod,-1,p)
            partial=[[v+mod*((int(a)-v)*q%p) for a,v in zip(new,old,strict=True)]
                     for new,old in zip(R[:k],partial,strict=True)]
            mod*=p
        else:
            continue
        used.append(p)
        rows=[]
        for v in partial:
            row=[rational_lift(x,mod) for x in v]
            if any(x is None for x in row):break
            d=lcm(*(x.denominator for x in row))
            rows.append([int(t*d) for t in row])
        if len(rows)!=k:
            continue
        try:
            verify_integer_annihilator(C,rows,free)
        except AssertionError:
            continue
        return {'integer_left_annihilator_rows':rows,'annotated_free_row_positions':free,
                'modular_reconstruction_primes':used,'certified_rank':m-k}
    return None
