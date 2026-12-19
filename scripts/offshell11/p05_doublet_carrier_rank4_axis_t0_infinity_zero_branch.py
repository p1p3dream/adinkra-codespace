"""Lift the simple Z=0 infinity branch with the parameter b free in F13[b]."""
import json
from pathlib import Path
from math import comb
import re
from hashlib import sha256

SRC="p05_doublet_carrier_rank4_projection_axis_divisor-20261202.json"
SHA="87029d669cd219359da3fff4e27ee6d93e589f9d849da60030409ade4d3a848d"

def add(a,b):
    v=[((a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0))%13 for i in range(max(len(a),len(b)))]
    while v and not v[-1]:v.pop()
    return tuple(v)

def mul(a,b):
    v=[0]*(len(a)+len(b))
    for i,x in enumerate(a):
        for j,y in enumerate(b):v[i+j]+=x*y
    return add(v,())

def run(order=24):
    source=(Path(__file__).resolve().parents[2]/"docs/11d-offshell-work/P05"/SRC).read_bytes()
    assert sha256(source).hexdigest()==SHA
    expr=json.loads(source)["monic_resultant_mod_13"].replace(" ","")
    raw=[]
    for term in re.findall(r"[+-]?[^+-]+",expr):
        a=-1 if term.startswith("-") else 1
        powers=[0,0,0]
        for f in term.lstrip("+-").split("*"):
            if f.isdigit():a*=int(f)
            else:
                m=re.fullmatch(r"x([123])(?:\^(\d+))?",f)
                assert m,f
                powers[int(m[1])-1]+=int(m[2] or 1)
        raw.append((powers,a))
    zero=()
    # w^8 R(12+1/w,b,Z/w); coefficient indexed by (w power,Z power).
    coeff={}
    for (i,j,k),a in raw:
        for h in range(i+1):
            d=8-h-k
            assert d>=0
            coeff[d,k]=add(coeff.get((d,k),zero),(0,)*j+(a*comb(i,h)*12**(i-h),))
    assert not coeff.get((0,0),zero) and len(coeff[0,1])==1
    der=int(coeff[0,1][0]); inv=pow(der,-1,13)
    def residual(v,n):
        # Horner evaluation truncated in w with coefficient ring F13[b].
        acc=[zero]*(n+1)
        for k in reversed(range(9)):
            nxt=[coeff.get((d,k),zero) for d in range(n+1)]
            for j,f in enumerate(acc):
                if f:
                    for h,q in enumerate(v[:n+1-j]):
                        if q:nxt[j+h]=add(nxt[j+h],mul(f,q))
            acc=nxt
        return acc
    v=[zero]
    for n in range(1,order+1):
        err=residual(v,n)
        assert not any(err[:n])
        v.append(mul((-inv,),err[n]))
    assert not any(residual(v,order))
    return dict(order=order,modulus=13,branch="Z(0)=0; w=1/t; x1=12+t; z=Z/w",
                parameter="b=x2 (indeterminate)",source_sha256=SHA,raw_R_Z_at_infinity=der,
                Z_coefficients_low_to_high_in_w_each_low_to_high_in_b=[[int(q) for q in f] for f in v],
                verified_residual_mod_w_power=order+1)

if __name__=="__main__":
    print(json.dumps(run(),indent=2))
