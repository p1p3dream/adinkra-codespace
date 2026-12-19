#!/usr/bin/env python3
"""Independent selected-cell replay using raw Eq. (39) trace/exterior solves."""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
import struct

from seal_vector_hook_fourform_gate import packed_gamma

FULL = (1 << 11) - 1
MASKS = {n: [sum(1 << v for v in xs) for xs in combinations(range(11), n)]
         for n in (1, 2, 3, 4, 5)}
PACK = struct.unpack("384b", packed_gamma())


def act(a, x):
    return (1 if x > 0 else -1) * PACK[a*32+abs(x)-1]


def eta(v):
    return -1 if v == 0 else 1


@lru_cache(None)
def word(m, x, lower=False):
    for a in reversed(range(11)):
        if m & (1 << a):
            x = act(a, x)
            if lower:
                x *= eta(a)
    return x


def cell(signed, row):
    return (1 if signed > 0 else -1) if abs(signed) == row+1 else 0


def ins(m,v):
    return (-1)**((m >> (v+1)).bit_count())


def exterior_order(a,b):
    return (-1)**sum((b & ((1 << v)-1)).bit_count()
                    for v in range(11) if a & (1 << v))


def row(b,z,triple,frame=1):
    assert tuple(sorted(set(triple), reverse=True)) == triple

    @lru_cache(None)
    def raw(m,v,d,e):
        def coef(a,c):
            unprojected = 11*cell(word(m,act(11,c+1),True),a) if v==b else 0
            corrected = cell(word(m,act(11,eta(v)*act(v,act(b,c+1))),True),a)
            return unprojected-corrected
        return coef(d,e)-coef(e,d)

    def trace(m,d,e):
        return sum(ins(m,v)*raw(m|(1<<v),v,d,e)
                   for v in range(11) if not m&(1<<v))

    def exterior(m,d,e):
        return Fraction(sum(eta(v)*ins(m^(1<<v),v)*raw(m^(1<<v),v,d,e)
                            for v in range(11) if m&(1<<v)),m.bit_count())

    totals = [Fraction(0),Fraction(0),Fraction(0)]
    for n,basis in MASKS.items():
        for j in basis:
            beta = word(1<<frame,act(11,word(j,z+1)),True)
            a = abs(beta)-1
            if a not in triple:
                continue
            off=triple.index(a)
            d,e=(s for s in triple if s!=a)
            sign=(-1)**off*(1 if beta>0 else -1)
            if n==1:
                totals[1] += sign*Fraction(trace(j,d,e),5)
            if n==2 and not j&(1<<b):
                w=j|(1<<b)
                amt=cell(word(w,act(11,e+1),True),d)-cell(word(w,act(11,d+1),True),e)
                totals[2] += sign*ins(j,b)*amt
            if n==3:
                totals[1] += sign*exterior(j,d,e)
            if n==4:
                totals[1] -= sign*Fraction(240*trace(j,d,e),7)
            if n==5:
                k=FULL^j
                totals[0] -= sign*exterior_order(k,j)*(-1 if j&1 else 1)*exterior(k,d,e)
    assert all(t.denominator==1 for t in totals)
    return [int(t) for t in totals]


if __name__=="__main__":
    for b,z in ((0,0),(1,0),(0,16),(2,0)):
        for tr in ((31,16,0),(16,1,0),(17,16,0),(18,17,4),(17,4,3)):
            vals=row(b,z,tr)
            if any(vals): print(b,z,tr,vals)
