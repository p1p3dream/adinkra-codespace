#!/usr/bin/env python3
"""Independent selected potential row via Weyl contractions, not CUDA PBW."""
import struct
from functools import lru_cache

from seal_vector_hook_fourform_gate import packed_gamma
from weight2_gravitino_templates import patterns, records

LIT=struct.unpack("384b",packed_gamma())


def sign(x):
    return 1 if x>0 else -1


def act(a,x):
    return sign(x)*LIT[a*32+abs(x)-1]


@lru_cache(None)
def word(mask,s):
    value=act(11,s+1)
    for a in reversed(range(11)):
        if mask&(1<<a):
            value=act(a,value)*(-1 if a==0 else 1)
    return value


def bilinear(p,d,e):
    v=act(11,act(p,e+1))
    return sign(v) if abs(v)==d+1 else 0


def sample(a,b,z,p,i):
    """Coefficient of q_p D_i Xi^b in psi_a of each of 31 candidates.

    D^3 is in the Weyl convention. It agrees with the PBW lower term
    once combined into any curl-kernel vector, for which the potential
    only contains the gradient symbol and the pure D^3 part is zero.
    """
    results=[]
    for kind in (0,1):
        for _,_,edges in patterns(kind):
            value=0
            for k,l,v,axis,c in records(a,kind,edges):
                s=next(e for e in range(32) if abs(word(l,e))==z+1)
                sw=c*sign(word(l,s))
                delta=[]
                # Use forward literal Clifford multiplication, rather
                # than the device's signed-permutation inverse.
                for f in range(32):
                    if v==b and f==s:
                        delta.append((f,11))
                    op=act(v,act(b,f+1))*(-1 if v==0 else 1)
                    if abs(op)==s+1:
                        delta.append((f,-sign(op)))
                if kind==1:
                    if axis==p:
                        value+=sw*sum(factor for f,factor in delta if f==i)
                    continue
                for e in range(32):
                    gamma=word(k,e);d=abs(gamma)-1
                    for f,factor in delta:
                        contractions=((f,d,e,1),(e,d,f,-1),(d,e,f,1))
                        value+=sw*sign(gamma)*factor*sum(
                            eps*bilinear(p,g,h) for j,g,h,eps in contractions if j==i)
            results.append(value)
    w=word(1<<a,i)
    results.append(sign(w) if b==p and abs(w)==z+1 else 0)
    assert len(results)==31
    return results


if __name__=="__main__":
    # By the polynomial Koszul argument the potential gauge response
    # must be q_a times the sole first-D spinor Xi extractor. Fix a unit.
    output=word(2,0)
    print(abs(output)-1,sign(output),sample(1,1,abs(output)-1,1,0))
