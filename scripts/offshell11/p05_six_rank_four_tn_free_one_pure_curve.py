"""Exact projected profile curve for the TN-free one-pure, two-full-readout case."""
from itertools import combinations
import json
import sympy as s
from p05_doublet_carrier_rank4_aligned_outer_one_octic_lift_no import MB,Bmat,ch,rh,th
from p05_doublet_carrier_spin4_returns import read

OUT=[0,1,2,3,12,13,14,15]
Q=s.QQ_I
J=Bmat[0][OUT,:].row_join(Bmat[1][OUT,:]).inv()
u,v=s.symbols('u v'); X,Y=s.symbols('x0:2'),s.symbols('y0:2')
frames=[[s.eye(4)[:,2*i:2*i+2].row_join(MB[i][j][12*j:12*j+4,:]) for j in (0,1)] for i in (0,1)]


def case(i):
    T=frames[i]; n=[t.nullspace()[0] for t in T]
    assert all(t.rank()==3 for t in T)
    N=s.Matrix.hstack(*n); assert N.rank()==2
    S=s.Matrix.hstack(*N.T.nullspace()).T
    assert S[:,:2].det()!=0
    beta=S[:,:2].inv()*S[:,2:]
    basis=[]
    for k in (0,1):
        Jk=J[4*k:4*k+4,:]
        A=s.Matrix.hstack(*(Jk[:,4*j:4*j+4]*T[j]*n[1-j] for j in (0,1)))
        assert A.rank()==2
        basis.append(s.Matrix.hstack(*A.T.nullspace()).T)
    src=s.diag(s.Matrix([X])*basis[0],s.Matrix([Y])*basis[1])*J
    def slot(k,j):return src[:,4*j:4*j+4]*frames[k][j]
    M=slot(1-i,0).col_join(slot(1-i,1))
    F=s.Poly(M.det(method='domain-ge'),*X,*Y,domain=Q).monic()
    assert {(sum(m[:2]),sum(m[2:])) for m in F.monoms()}=={(2,2)}
    sub=dict(zip(X+Y,[1,u,1,v]))
    f=s.Poly(F.as_expr().subs(sub),u,v,domain=Q)
    a,b,c=[s.Poly(f.as_expr().coeff(v,k),u,domain=Q) for k in (2,1,0)]
    disc=b*b-4*a*c
    assert disc.degree()==4 and disc.gcd(disc.diff()).is_one
    assert a.gcd(b).gcd(c).is_one and max(a.degree(),b.degree(),c.degree())==2
    # Compute in the function field of the smooth curve without choosing a point.
    def nz(w):return not s.Poly(w,u,v,domain=Q).rem(f).is_zero
    ker=M.subs(sub).adjugate(method='domain-ge')[:,0]
    assert any(nz(w) for w in ker[2:,:])
    chosen=[]
    for j in (0,1):
        U=slot(i,j).subs(sub)
        assert any(nz(U[:,list(cols)].det()) for cols in combinations(range(4),2))
        C=(T[j]*n[1-j]).row_join(frames[1-i][j]*ker)
        rows=next(rows for rows in combinations(range(4),2) if nz(C[list(rows),:].det()))
        chosen.append(rows)
    return dict(pure_side=i,middle_offset=[[str(x) for x in row] for row in beta.tolist()],
                response_frames=[[[str(x) for x in row] for row in t.tolist()] for t in basis],
                projected_curve=str(F.as_expr()),affine_discriminant=str(disc.monic().as_expr()),
                generic_slot_constraint_minor_rows=chosen)


if __name__=='__main__':
    _,atlas=read('p05_doublet_carrier_rank4_both_two_middle_two_pure_atlas-20261202.json',
                 '879e1f95302f612ea03ff7de6917ba8573b864caf4299e823e9c1e145ea7e0ae')
    print(json.dumps(dict(sources=[ch,rh,th,atlas],cases=[case(i) for i in (0,1)],
                          scope='TN-free; one pure side; both of its outer-slot graph-plus-middle reads on E have rank two'),
                     indent=2))
