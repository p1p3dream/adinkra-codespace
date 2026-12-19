"""Exterior algebra for the first vector/scalar gauge coupling. No field equations."""
from collections import defaultdict
from itertools import combinations
import json
import sympy as s

def add(*args):
    o=defaultdict(int)
    for a in args:
        for k,v in a.items():o[k]+=v
    return {k:s.expand(v) for k,v in o.items() if s.expand(v)}
def mul(a,c):return {k:c*v for k,v in a.items()}
def wedge(a,b):
    out=[]
    for x,v in a.items():
        for y,w in b.items():
            if not set(x)&set(y):
                out.append({tuple(sorted(x+y)):(-1)**sum(i>j for i in x for j in y)*v*w})
    return add(*out)
def line(i):return {(i,):1}
def inner(i,a):
    return {tuple(j for j in k if j!=i):(-1)**k.index(i)*v for k,v in a.items() if i in k}
def main():
    z=lambda i,c:add(line(i),mul(line(i+1),c))
    omega=wedge(z(5,s.I),z(9,-s.I))
    # Internal adjoint (primitive 1,1), not the Kahler trace.
    assert all(not inner(i+1,inner(i,omega)) for i in (5,7,9))
    highest=wedge(wedge(z(5,s.I),z(7,-s.I)),z(9,-s.I))
    assert inner(7,highest)==mul(omega,-1)
    k={(i,):t for i,t in enumerate(s.symbols('k0:5'))}
    a={(i,):t for i,t in enumerate(s.symbols('a0:5'))}
    n=line(7);b,q,alpha=s.symbols('b q alpha')
    p=add(k,mul(n,q))
    build=lambda a,b:wedge(add(a,mul(n,b)),omega)
    C=build(a,b); F=wedge(p,C)
    G=add(mul(a,q),mul(k,-b))
    assert F==add(wedge(wedge(k,a),omega),wedge(wedge(n,G),omega))
    shift=build(mul(k,alpha),q*alpha)
    assert shift==mul(wedge(p,omega),alpha) and not wedge(p,shift)
    assert add(mul(add(a,mul(k,alpha)),q),mul(k,-(b+q*alpha)))==G
    # Wrong scalar charge cannot be a three-form gauge shift at independent k,q.
    assert wedge(p,build(mul(k,alpha),-q*alpha))
    print(json.dumps(dict(schema='p05-six-adjoint-form-gauge-v1',direction=7,
        contraction='i_7 A_high = -omega',omega='z1 wedge conjugate(z3)',
        transformations=['delta a = k alpha','delta b = q alpha'],
        curvature=['k wedge a','q a - k b'],arbitrary_external_momentum_variables=5,
        surviving_wrong_sign_curvature_cells=len(wedge(p,build(mul(k,alpha),-q*alpha))),
        applies_before_Euler=True),indent=2))
if __name__=='__main__':main()
