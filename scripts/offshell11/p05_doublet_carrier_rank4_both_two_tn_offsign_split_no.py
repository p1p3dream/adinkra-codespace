"""Exclude both-line physical slots for off-sign TN-present (2,2)."""
from itertools import product
import json

import sympy as s
from sympy.polys.matrices import DomainMatrix

from p05_doublet_carrier_rank4_aligned_outer_one_octic_lift_no import Bmat,A,B,ch,rh,th
from p05_doublet_carrier_rank4_pure_outer_core_generic_no import P,I,mat
from p05_doublet_carrier_spin4_returns import read

x,y,a,b,c,d=s.symbols('x y a b c d')
VARS=(x,y,a,b,c,d)
OUTER=[0,1,2,3,12,13,14,15]


def mons(i,j,k):
    return [(i-l,l,j-v,v,k-w,w)
            for l,v,w in product(range(i+1),range(j+1),range(k+1))]


def main():
    _,gate=read('p05_doublet_carrier_rank4_both_two_tn_present_signed_gate-20261202.json',
                '987c2825033a3c24dcd7fc38064b16f7ab065ec59e54218e1a99200c4d95e9a3')
    _,sig=read('p05_doublet_carrier_rank4_both_two_tn_present_signed_exceptions_no-20261202.json',
               'd6e0ba22f672a5556251821acf5edb401d844c7ed91271b69095254c3fb89117')
    assert s.isprime(P) and I**2%P==P-1
    def co(m):return s.Matrix(mat(m,I).tolist())
    def poly(e):return s.Poly(e,*VARS,modulus=P)
    def red(m):return m.applyfunc(lambda e:poly(e).as_expr())
    h=s.Matrix([[a*x,a*y,b*x,b*y]])
    J=co(Bmat[0][OUTER,:].row_join(Bmat[1][OUTER,:]).inv())
    E=red((c*h).row_join(d*h)*J)
    last=E[:,4:]
    Z=s.diag(s.Matrix([-y,x]),s.Matrix([-y,x]))
    # The two component blocks of each last-slot response must lie
    # in the same row line (x,y).
    fs=[poly(e) for M in Bmat for e in red(last*co(M[OUTER[4:],:])*Z)]
    N=s.Matrix.hstack(*A.row_join(B).nullspace())
    assert N.shape==(8,2)
    N=co(N)
    fs.append(poly((h*N[:4,:]).col_join(h*N[4:,:]).det()))
    degree=(3,3,2)
    basis=mons(*degree)
    ix={v:i for i,v in enumerate(basis)}
    rows=[]
    for f in fs:
        ds={tuple(sum(u[2*j:2*j+2]) for j in range(3)) for u in f.monoms()}
        assert len(ds)==1
        ds=next(iter(ds))
        for mult in mons(*(j-k for j,k in zip(degree,ds))):
            row=[0]*len(basis)
            for m,v in f.terms():
                row[ix[tuple(a+b for a,b in zip(m,mult))]]=int(v)%P
            rows.append(row)
    _,sel=DomainMatrix.from_Matrix(s.Matrix(rows).T).convert_to(s.GF(P)).rref()
    assert len(rows)==60 and len(basis)==len(sel)==48
    det=int(DomainMatrix.from_Matrix(s.Matrix([rows[i] for i in sel])).convert_to(s.GF(P)).det())%P
    assert det
    print(json.dumps(dict(inputs=[ch,rh,th,gate,sig],prime=P,i_image=I,target_degree=degree,
                          shape=[len(rows),len(basis)],minor_rows=sel,minor_det=det),indent=2))


if __name__=='__main__':
    main()
