"""Exclude original (2,2) with common middle rank one by a cubic span certificate."""
import argparse
from itertools import combinations
import json

import sympy as s
from sympy.polys.matrices import DomainMatrix

from p05_doublet_carrier_rank4_aligned_outer_one_octic_lift_no import MB, Bmat, A, B, ch, rh, th


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--side',type=int,choices=(0,1),default=0)
    side=ap.parse_args().side
    p,i=1009,469
    assert s.isprime(p) and i*i%p==p-1
    variables=s.symbols('x y z w')
    h=s.Matrix([variables])
    def scalar(v):
        def rat(e):
            n,d=map(int,e.as_numer_denom())
            return n*pow(d,-1,p)%p
        a,b=v.as_real_imag()
        return (rat(a)+i*rat(b))%p
    def poly(v):
        return s.Poly(v,*variables,modulus=p)
    def red(m):
        return m.applyfunc(lambda v:poly(v).as_expr())

    outer=[0,1,2,3,12,13,14,15]
    j=Bmat[0][outer,:].row_join(Bmat[1][outer,:]).inv()
    e=red(s.diag(h,h)*j.applyfunc(scalar))
    joined=A.row_join(B)
    assert joined.rank()==6
    n=s.Matrix.hstack(*joined.nullspace()).applyfunc(scalar)
    assert n.rank()==2
    tn=poly((h*n[:4,:]).col_join(h*n[4:,:]).det()).as_expr()

    # On the two physical rows of E stack the
    # graph and middle reads from its first and last channels.
    c=[]
    for channel in (0,1):
        off=4*channel+2*side
        g=e[:,off:off+2]
        m=red(e*MB[side][channel][outer,:].applyfunc(scalar))
        c.append(g.row_join(m))
    c=c[0].col_join(c[1])
    triples=list(combinations(range(4),3))
    polys=[poly(tn*v) for v in variables]+[
        poly(c.extract(r,k).det(method='domain-ge')) for r in triples for k in triples]
    mon=sorted(s.polys.monomials.itermonomials(variables,3,3),key=str)
    m=s.Matrix([[int(g.coeff_monomial(t))%p for t in mon] for g in polys])
    det=int(DomainMatrix.from_Matrix(m).convert_to(s.GF(p)).det())%p
    assert m.shape==(20,20) and det
    print(json.dumps(dict(inputs=[ch,rh,th],prime=p,i_image=i,side=side,
                          monomials=list(map(str,mon)),coefficients=[[int(v) for v in row] for row in m.tolist()],
                          cubic_span_determinant=det),indent=2))


if __name__=='__main__':
    main()
