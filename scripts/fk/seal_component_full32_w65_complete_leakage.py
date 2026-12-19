#!/usr/bin/env python3
"""Targeted exact remaining 560 and 1200 leakage weights of the sealed W65 embedding."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations
from math import prod
import json
from pathlib import Path
from sympy import Matrix

from seal_component_euler_action_signature import sha
from seal_component_full32_spin10_branching import add, convolve, RHO, ZERO, weight_sum


A120=(2,2,2,0,0)
W560=(3,3,1,1,-1)
W1200=(3,3,3,1,1)
S16=(1,1,1,1,-1)
RS144=(3,1,1,1,1)
M144=(3,1,1,1,-1)
M720=(5,1,1,1,1)


def roots():
    ch=[m for m in range(32) if m.bit_count()%2==0]
    ix={m:j for j,m in enumerate(ch)}
    sw=[tuple(1-2*((m>>i)&1) for i in range(5)) for m in ch]
    vw=[tuple((2 if j%2==0 else -2) if i==j//2 else 0 for i in range(5)) for j in range(10)]
    sym=list(combinations_with_replacement(range(10),2))
    mv=Counter(weight_sum(tuple(vw[i] for i in ij)) for ij in sym)
    mv[ZERO]-=1
    a3=Counter(weight_sum(tuple(vw[i] for i in ij)) for ij in combinations(range(10),3))
    sf=Counter(sw)
    w3=Counter(weight_sum(c) for c in combinations(sw,3))
    ru=[(tuple(RHO[i]-e[i]*RHO[p[i]] for i in range(5)),
         (-1)**sum(a>b for i,a in enumerate(p) for b in p[i+1:]))
        for p in permutations(range(5)) for e in sw]

    def mult(char,hw):
        return sum(s*char[add(hw,w)] for w,s in ru)

    def dimension(hw):
        v=add(hw,RHO)
        d=prod(Fraction(v[i]**2-v[j]**2,RHO[i]**2-RHO[j]**2)
               for i,j in combinations(range(5),2))
        assert d.denominator==1
        return int(d)

    for c,hw,dim in ((convolve(sf,mv),(M144,M720),864),
                     (convolve(sf,a3),(S16,RS144,W560,W1200),1920)):
        assert all(mult(c,w)==1 for w in hw) and sum(map(dimension,hw))==dim, [(w,mult(c,w),dimension(w)) for w in hw]
        assert sum(c.values())==dim
    assert sum(w3.values())==560 and mult(w3,W560)==1 and dimension(W560)==560
    assert dimension(W1200)==1200
    target=convolve(w3,mv)
    assert [mult(target,w) for w in (S16,RS144,W560,W1200)]==[0,1,1,1]
    # In the scalar branch the test product wedges to the unique
    # highest monomial. Exterior creation composed with its adjoint
    # is 3I on degree three, fixing the test product's channel purity.
    def monomials(degree,weight):
        return [t for t in combinations(range(16),degree)
                if weight_sum(tuple(sw[j] for j in t))==weight]

    pairs=monomials(2,A120)
    x560=sw.index(tuple(x-y for x,y in zip(W560,A120)))
    assert len(pairs)==1 and x560 not in pairs[0]
    assert monomials(3,W560)==[tuple(sorted((x560,)+pairs[0]))]
    assert tuple(x-y for x,y in zip(W1200,A120))==max(sw)

    def mode(w,i,new):
        if bool(w>>i&1)==bool(new):
            return None,0
        return w^(1<<i),(-1)**((w&((1<<i)-1)).bit_count())

    def spin_raise(r,j):
        w=ch[j]
        m,s=mode(w,r if r<4 else 3,0)
        if not s:
            return None,0
        n,t=mode(m,r+1 if r<4 else 4,r<4)
        return (ix[n],s*t) if t else (None,0)

    def vector_raise(r,j):
        if r<4:
            if j==2*(r+1):
                return 2*r,-1
            if j==2*r+1:
                return 2*(r+1)+1,1
        elif j==7:
            return 8,1
        elif j==9:
            return 6,-1
        return None,0

    def raise_tuple(r,state,spin):
        u=defaultdict(int)
        for i,j in enumerate(state):
            k,s=(spin_raise if spin else vector_raise)(r,j)
            if not s:
                continue
            st=state[:i]+(k,)+state[i+1:]
            if spin:
                if len(set(st))!=len(st):
                    continue
                s*=(-1)**sum(x>y for h,x in enumerate(st) for y in st[h+1:])
            u[tuple(sorted(st))]+=s
        return u

    checked=[]
    def highest(deg,lam):
        basis=[(f,h) for f in combinations(range(16),deg) for h in sym
               if add(weight_sum(tuple(sw[j] for j in f)),weight_sum(tuple(vw[i] for i in h)))==lam]
        eq=defaultdict(lambda:[0]*len(basis))
        for c,(f,(i,j)) in enumerate(basis):
            if i%2==0 and j==i+1:
                eq[("trace",f)][c]+=1
            for r in range(5):
                for k,s in raise_tuple(r,f,True).items():
                    eq[(r,k,(i,j))][c]+=s
                for k,s in raise_tuple(r,(i,j),False).items():
                    eq[(r,f,k)][c]+=s
        m=Matrix(list(eq.values()))
        ns=m.nullspace()
        assert len(ns)==1
        checked.append({"degree":deg,"double_weight":lam,"weight_space_dimension":len(basis),
                        "raising_and_trace_rank":len(basis)-1})
        return dict(zip(basis,ns[0]))

    def dot(a,b):
        return sum(Fraction(1,1 if v[0]==v[1] else 2)*u*b.get((f,v),0)
                   for (f,v),u in a.items())

    def wedge(a,x):
        return {(tuple(sorted((x,)+f)),h):(-1)**sum(x>j for j in f)*s
                for (f,h),s in a.items() if x not in f}

    a=highest(2,A120)
    assert dot(a,a)==Fraction(63,5)
    out={}
    for name,hw,purity in (("560",W560,Fraction(1,3)),("1200",W1200,Fraction(1))):
        b=highest(3,hw)
        w=tuple(z-y for z,y in zip(hw,A120))
        x=sw.index(w)
        q=dot(b,wedge(a,x))
        assert q!=0
        mag=Fraction(7,5)*q*q/(dot(b,b)*dot(a,a)*purity)
        out[name]={"polarized_charge_double_weight":w,"highest_overlap":str(q),
                   "highest_norm":str(dot(b,b)),"positive_unit_channel_gram":str(mag)}
    # Negative scalar branch has pure wedge: old-normalized norm² 2/5
    # times wedge-wedge^*=3 on Lambda^3 spin; it has no 1200 channel.
    n560=Fraction(6,5)
    l560=Fraction(out["560"]["positive_unit_channel_gram"])-n560
    l1200=Fraction(out["1200"]["positive_unit_channel_gram"])
    assert (l560,l1200)==(0,1)
    assert 7*l560+15*l1200==15  # all-charge polarized diagonal/traceless control
    return checked,out,l560,l1200


def seal(w65,mixed):
    data=json.loads(mixed.read_bytes())
    assert data["source_sha256"]["W65"]==sha(w65)
    assert data["combined_RS_leakage_real_inertia"]==[288,288,0]
    positive,negative,zero=data["metric_plus_threeform_RS_real_inertia"]
    kernel=data["old_scalar_and_threeform_trace_leakage_kernel_dimension"]
    a,b,d,e=roots()
    gram=[positive,negative,zero+kernel]
    for coefficient,multiplicity in ((d,1120),(e,2400)):
        gram[0 if coefficient>0 else 1 if coefficient<0 else 2]+=multiplicity
    assert gram==[4128,288,1184] and sum(gram)==32*175
    # The 560 is injective into the positive branch even though the
    # signed sum cancels. No other channel contributes extra kernel.
    assert Fraction(b["560"]["positive_unit_channel_gram"])>0
    radical=gram[2]-kernel
    mixed_diag_3form=(
        Fraction(data["ambient_same_RS_row_threeform_amplitude_squared"])
        +Fraction(data["ambient_separate_RS_row_threeform_amplitude_squared"])
        -data["normalized_old_threeform_RS_Gram_scalar"])
    metric_non_RS=positive-288
    trace=metric_non_RS+288*(-5+mixed_diag_3form)+1120*d+2400*e
    assert trace==0 and radical==1120
    return {"schema":"11d-W65-complete-collective-boson-leakage-gram-v1",
            "source_sha256":{"w65":sha(w65),"mixed_RS":sha(mixed)},
            "added_exact_highest_weight_systems":a,"ambient_threeform_creation_channels":b,
            "scalar_560_product_projection_norm_squared":"1/3",
            "negative_scalar_560_Gram_magnitude":"6/5",
            "signed_remaining_auxiliary_Gram":{"560":str(d),"1200":str(e)},
            "full_real_collective_Gram_inertia":gram,
            "full_Gram_trace_check":int(trace),
            "true_vector_leakage_kernel_dimension":kernel,
            "actual_collective_leakage_rank":sum(gram)-kernel,
            "actual_image_radical_dimension":radical,
            "necessary_ambient_auxiliary_signed_dimensions":[gram[0]+radical,gram[1]+radical],
            "scope":"complete Gram of old-boson charge leakage for the sealed W65 timelike embedding; not Lorentz/null or full auxiliary closure"}


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for name in ("w65","mixed","output"):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    z=seal(a.w65,a.mixed)
    with a.output.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
    print(z)
