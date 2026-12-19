"""Exact three spectral idempotents on the multiplicity-free 1+10+54 branch."""
from fractions import Fraction
import json

def mul(a,b):
    c=[Fraction(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]+=x*y
    return c
def run():
    # D5 long roots have square 2, rho=(4,3,2,1,0).
    em=[m*(m+8) for m in range(3)]
    poly=[Fraction(1)]
    for e in em:poly=mul(poly,[-e,1])
    ps=[]
    for i,e in enumerate(em):
        p=[Fraction(1)]
        for j,v in enumerate(em):
            if j!=i:p=mul(p,[Fraction(-v,e-v),Fraction(1,e-v)])
        assert [sum(a*t**k for k,a in enumerate(p)) for t in em]==[int(i==j) for j in range(3)]
        ps.append(p)
    assert [sum(v) for v in zip(*ps)]==[1,0,0]
    for i,a in enumerate(ps):
        for j,b in enumerate(ps):
            v=mul(a,b)
            if i==j:
                for k,x in enumerate(a):v[k]-=x
            for k in range(len(v)-1,2,-1):
                q=v[k]
                for n,c in enumerate(poly):v[k-3+n]-=q*c
            assert not any(v)
    return dict(scope="Generic multiplicity-free Spin(10) 1+10+54. No integral field or gauge module assumed.",
                eigenvalues=em,minimal_polynomial_low_to_high=list(map(int,poly)),
                projectors_low_to_high=[[str(x) for x in p] for p in ps],
                nontrivial_projectors_up_to_complement=3)
if __name__=='__main__':print(json.dumps(run(),indent=2))
