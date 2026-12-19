"""Exclude the TN-present off-sign case with both graph stacks invertible."""
import json

import sympy as s
from sympy.polys.matrices import DomainMatrix

from p05_doublet_carrier_rank4_aligned_outer_one_octic_lift_no import (
    A,B,MB,Bmat,mu,Hn,Dlt,ch,rh,th,
)
from p05_doublet_carrier_spin4_returns import read

Q=s.QQ_I
a,b,x,y,z,w,p,q,u,v=s.symbols('a b x y z w p q u v')
HS=(x,y,z,w)
OUTER=[0,1,2,3,12,13,14,15]


def main():
    _,sign=read('p05_doublet_carrier_rank4_both_two_tn_present_signed_gate-20261202.json',
                '987c2825033a3c24dcd7fc38064b16f7ab065ec59e54218e1a99200c4d95e9a3')
    _,slot=read('p05_doublet_carrier_rank4_both_two_tn_double_slot_glue-20261202.json',
                '6f8773e9d735cbfa6ebcb5314c9e6fe29c3e416920aaf3a3417fe8acb821eb6f')
    assert mu==-s.eye(2)
    D=Dlt[0]
    assert all(Hn[0][j]==Hn[1][1-j] and D[j]==Dlt[1][1-j] for j in (0,1))
    coeff=s.Matrix([[m[0,0],m[0,2]] for m in D])
    assert coeff.det()
    assert all(D[j]==s.Matrix.hstack(*(coeff[j,k]*s.eye(2) for k in (0,1))) for j in (0,1))
    F=Bmat[0][OUTER,:];G=Bmat[1][OUTER,:]
    J=F.row_join(G).inv()
    h=s.Matrix([HS])
    E=((a*h).row_join(b*h)*J).applyfunc(s.expand)
    C=[];Bs=[];ds=[]
    for i in (0,1):
        gg=[];mm=[]
        for j in (0,1):
            k=4*j+2*i
            gg.append(E[:,k:k+2])
            mm.append(E*MB[i][j][OUTER,:])
        g=gg[0].col_join(gg[1]);m=mm[0].col_join(mm[1])
        C.append((g if i==0 else g*mu.inv()).row_join(m))
        Bs.append((g.adjugate()*m).applyfunc(s.expand))
        ds.append(s.expand(g.det()))
    stack=C[0].col_join(C[1])
    quartic=s.Poly(stack.subs({a:1,b:0}).det(method='domain-ge'),*HS,domain=Q)
    total=s.Poly(stack.det(method='domain-ge'),*HS,a,b,domain=Q)
    assert quartic.total_degree()==4
    assert total==s.Poly((a*a-b*b)**2*quartic.as_expr(),*HS,a,b,domain=Q)
    raw=(ds[1]*Bs[0]-ds[0]*mu*Bs[1]).applyfunc(s.expand)
    for sgn in (1,-1):
        assert raw.subs({a:1,b:sgn}).applyfunc(s.expand).is_zero_matrix

    N=s.Matrix.hstack(*A.row_join(B).nullspace())
    assert N.shape==(8,2)
    T=(h*N[:4,:]).col_join(h*N[4:,:]).det()
    sub=dict(zip(HS,(p*u,p*v,q*u,q*v)))
    cp=quartic.as_expr().subs(sub,simultaneous=True)
    tp=T.subs(sub,simultaneous=True)
    for a0,b0,var in [(cp.subs({p:0,q:1,u:1}),tp.subs({p:0,q:1,u:1}),v),
                      (cp.subs({u:0,v:1,p:1}),tp.subs({u:0,v:1,p:1}),q)]:
        assert s.Poly(a0,var,domain=Q).gcd(s.Poly(b0,var,domain=Q)).is_one
    assert tp.subs({p:0,u:0,q:1,v:1})
    cp,tp=[s.expand(e.subs({p:1,u:1})) for e in (cp,tp)]
    rs=s.subresultants(cp,tp,v)
    R=s.Poly(rs[-1],q,domain=Q).monic()
    assert R.degree()==16 and R.is_irreducible
    S=s.Poly(rs[-2],v)
    assert S.degree()==1
    lead=s.Poly(S.nth(1),q,domain=Q).rem(R)
    inv=lead.invert(R)
    assert (lead*inv).rem(R).is_one
    vf=(-s.Poly(S.nth(0),q,domain=Q)*inv).rem(R)
    for form in (cp,tp):
        r=s.Poly(0,q,domain=Q)
        for e in s.Poly(form,v).all_coeffs():
            r=(r*vf+s.Poly(e,q,domain=Q)).rem(R)
        assert r.is_zero

    prime,i,q0,v0=101,10,79,19
    assert s.isprime(prime) and i*i%prime==prime-1
    def red(e):
        aa,bb=s.sympify(e).as_real_imag()
        def rat(t):
            n,d=map(int,t.as_numer_denom())
            return n*pow(d,-1,prime)%prime
        return (rat(aa)+i*rat(bb))%prime
    assert red(R.eval(q0))==0 and red(vf.eval(q0))==v0 and red(lead.eval(q0))
    zsub=dict(zip(HS,(1,v0,q0,q0*v0)))
    numer=raw.subs(zsub)*s.Matrix([-v0,1])
    def coeffs(e):
        f=s.Poly(e,a,b,domain=Q)
        r=s.Poly.from_dict({m:red(k) for m,k in f.terms()},a,b,modulus=prime)
        r=r.exquo(s.Poly(a*a-b*b,a,b,modulus=prime))
        return [int(r.coeff_monomial(m))%prime for m in (a*a,a*b,b*b)]
    l,r=map(coeffs,numer)
    syl=s.Matrix([l+[0],[0]+l,r+[0],[0]+r])
    det=int(DomainMatrix.from_Matrix(syl).convert_to(s.GF(prime)).det())%prime
    assert det
    print(json.dumps(dict(inputs=[sign,slot,ch,rh,th],quartic=str(quartic.as_expr()),
                          determinant_factor='(a^2-b^2)^2',TN_quadric=str(T),
                          pair_copy_eliminant=str(R.as_expr()),pair_direction_reconstruction=str(vf.as_expr()),
                          boundary_patches_empty=3,prime=prime,i_image=i,copy_ratio_image=q0,
                          pair_direction_image=v0,divided_quadratic_rows=[l,r],resultant=det),indent=2))


if __name__=='__main__':
    main()
