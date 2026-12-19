"""Spin(4)-resolved necessary auxiliary floor for an isolated massless 5D gravitino module."""
import json
from collections import Counter
from itertools import combinations_with_replacement
# (a,b) are dimensions of irreps of SU(2)L and SU(2)R (external rotations).
def tensor(x,y):
    ans=Counter()
    for (a,b),n in x.items():
        for (c,d),m in y.items():
            for i in range(abs(a-c)+1,a+c,2):
                for j in range(abs(b-d)+1,b+d,2):ans[i,j]+=n*m
    return ans
def dim(x):return sum(a*b*n for (a,b),n in x.items())
one=Counter({(1,1):1});v=Counter({(2,2):1})
spin=Counter({(2,1):1,(1,2):1})
twoform=Counter({(3,1):1,(1,3):1})
def mult(n,x):return Counter({k:n*c for k,c in x.items() if n})
def label(x):return {str(k):v for k,v in sorted(x.items())}
def main():
    # Lambda^(even/odd) [(2,1)+(1,2)] at a nonzero temporal covector.
    even=mult(4,one)+v;odd=mult(2,spin)
    assert dim(even)==dim(odd)==8
    rf=tensor(v,spin)+spin # spatial vector-spinor after spinor gauge, plus one Dirac spinor
    assert dim(rf)==20
    out=[]
    for r in range(3): # number of two-form presentations among the two spin-one wave partners
        rb=mult(2-r,v)+mult(r,twoform)
        entries=[(p,a,b) for p in range(2) for a in range(1,5) for b in range(1,5) if a*b<=4]
        fits=[]
        for n in range(1,5):
            for m in combinations_with_replacement(entries,n):
                if sum(a*b for p,a,b in m)>4:continue
                e=Counter((a,b) for p,a,b in m if p==0);f=Counter((a,b) for p,a,b in m if p==1)
                B=tensor(e,even)+tensor(f,odd);F=tensor(e,odd)+tensor(f,even)
                if not (rf-F) and not (rb-B):fits.append((dim(B),m,B,F))
        assert min(c[0] for c in fits)==32
        tgt=((1,1,2),(1,2,1))
        D,_,B,F=next(c for c in fits if c[1]==tgt)
        baux=B-rb; fau=F-rf
        # A 5D two-form restricts to twoform + v; a 5D vector to v + one.
        assert baux==mult(2-r,twoform+v)+mult(2*r,v+one)+mult(4-2*r,one)
        assert fau==mult(3,spin)
        out.append(dict(two_form_presentations=r,ordinary=[dim(rb),dim(rf)],
            min_each=D,aux_counts=[dim(baux),dim(fau)],aux_boson_character=label(baux),
            aux_fermion_character=label(fau),passing_multiplicity_modules_at_floor=[
                list(m) for d,m,B0,F0 in fits if d==D]))
    print(json.dumps(dict(schema='p05-5d-gravitino-rest-fibre-floor-v1',cases=out,
        scope='complex temporal fibre, additive unchanged ordinary gauge quotient, eight real 5D charges, external Spin(4); necessary only'),indent=2))
if __name__=='__main__':main()
