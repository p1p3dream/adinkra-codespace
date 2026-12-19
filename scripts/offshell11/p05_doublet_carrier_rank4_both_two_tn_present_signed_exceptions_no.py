"""Close the extra-slot signed TN-present cases by a paired lift resultant."""
from itertools import combinations
import json

import sympy as s

from p05_doublet_carrier_rank4_aligned_outer_one_octic_lift_no import (
    MB,Bmat,Hn,Dlt,A,B,mu,ch,rh,th,
)
from p05_doublet_carrier_rank4_pure_outer_core_generic_no import mat,P,I,scalar
from p05_doublet_carrier_spin4_returns import read

Q=s.QQ_I
a,b,c,d,u=s.symbols('a b c d u')
OUTER=[0,1,2,3,12,13,14,15]


def main():
    _,low=read('six-rank-three-signed-outer-middle-no-20261202.json',
               '64b4fe49e2c2649cc5ca66709710345b814c2c7531ea577e7eae666058b2a6ad')
    _,regular=read('p05_doublet_carrier_rank4_both_two_tn_present_signed_core_no-20261202.json',
                   '60d87c9ac8e211751e6cc2d01f4941b59df49fe8ea9d3241abda112fcb17c09b')
    _,cube=read('p05_doublet_carrier_rank4_both_two_middle_one_no-20261202.json',
                '517a95bef85ff13f8d44e6a4d35cf03b14c5665a50dd71252d92a90fff72a9ed')
    assert mu==-s.eye(2) and s.isprime(P) and I**2%P==P-1
    rev=s.zeros(8)
    for j in range(4):
        rev[2*j:2*j+2,6-2*j:8-2*j]=-s.eye(2)
    for j in (0,1):
        assert rev*Bmat[j][OUTER,:]==Bmat[1-j][OUTER,:]
        assert Hn[0][j]==Hn[1][1-j] and Dlt[0][j]==Dlt[1][1-j]
        assert rev*MB[1][1-j][OUTER,:]==MB[0][j][OUTER,:]
    U=s.Matrix([[a,b],[c,d]])
    L=s.eye(2).col_join(s.zeros(2))
    R=s.zeros(2).col_join(s.eye(2))
    S=(MB[0][0][:4,:]-L*U).row_join(MB[1][0][:4,:]+R*U)
    F=[s.Poly(S.extract(i,j).det(method='domain-ge'),a,b,c,d,domain=s.QQ).clear_denoms()[1].as_expr()
       for i in combinations(range(4),3) for j in combinations(range(4),3)]
    gb=s.groebner(F,a,b,c,d,domain=s.QQ)
    assert len(gb.polys)==4
    sub={v:v-f.as_expr() for v,f in zip((a,b,c),gb.polys[:3])}
    assert all(g.degree(v)==1 and g.as_expr().coeff(v)==1 and not r.has(a,b,c)
               for (v,r),g in zip(sub.items(),gb.polys[:3]))
    elim=s.Poly(gb.polys[-1].as_expr(),d,domain=Q)
    fac=elim.factor_list()[1]
    assert sorted((f.degree(),m) for f,m in fac)==[(1,1),(1,1),(2,1),(2,1)]
    N=s.Matrix.hstack(*A.row_join(B).nullspace())
    assert N.shape==(8,2)
    def co(A):
        return s.Matrix(mat(A,I).tolist())
    def residue(a):
        return s.Poly.from_dict({k:scalar(v,I) for k,v in s.Poly(a,d,u,domain=Q).terms()},
                                d,u,modulus=P).as_expr()
    out=[]
    for f,multiplicity in fac:
        assert f.is_irreducible and multiplicity==1
        def ex(e):return s.Poly(e,d,domain=Q).rem(f).as_expr()
        SS=S.subs(sub,simultaneous=True).applyfunc(ex)
        ii,jj=next((j,k) for j in combinations(range(4),2) for k in combinations(range(4),2)
                   if ex(SS.extract(j,k).det()))
        other=[j for j in range(4) if j not in ii]
        K=s.zeros(2,4)
        for r,j in enumerate(other):K[r,j]=1
        d0=ex(SS.extract(ii,jj).det())
        inv=s.Poly(d0,d,domain=Q).invert(f).as_expr()
        vv=(-SS.extract(other,jj)*SS.extract(ii,jj).adjugate()*inv).applyfunc(ex)
        for j,k in enumerate(ii):K[:,k]=vv[:,j]
        assert (K*SS).applyfunc(ex).is_zero_matrix
        beta=U.subs(sub,simultaneous=True).applyfunc(ex)
        p=s.Poly(residue(f.as_expr()),d,modulus=P)
        assert p.degree()==f.degree() and s.Poly(residue(d0),d,modulus=P).gcd(p).is_one

        def r(a):
            z=s.Poly(a,u,d,modulus=P)
            if z.is_zero:return 0
            return sum(s.Poly.from_dict({k[1]:c for k,c in z.terms() if k[0]==i},d,
                                        modulus=P).rem(p).as_expr()*u**i for i in range(z.degree(u)+1))

        results=[]
        for sign in (1,-1):
            # Each row of the lifted physical slot plane has the required sign.
            basis=(K.row_join(-sign*K[:,2:].row_join(K[:,:2]))).applyfunc(ex)
            assert (basis*Bmat[1][OUTER,:]-sign*basis*Bmat[0][OUTER,:]).applyfunc(ex).is_zero_matrix
            H=(basis*Bmat[0][OUTER,:]).applyfunc(ex)
            h=(H[:1,:]+u*H[1:,:])
            t0=h*N[:4,:]
            t2=h*N[4:,:]
            oq=s.Poly(t0.col_join(t2).det(method='domain-ge'),u)
            q=s.Poly(sum(ex(oq.nth(j))*u**j for j in range(3)),u)
            assert q.degree()==2
            qmod=s.Poly(r(residue(q.as_expr())),u)
            lc=s.Poly(qmod.nth(2),d,modulus=P)
            assert lc.gcd(p).is_one
            qmod=s.Poly(r(qmod.as_expr()*lc.invert(p).as_expr()),u)
            assert qmod.LC()==1
            # Good residue reduction of the monic quadratic extension in u.
            def e(a):return r(s.Poly(r(a),u).rem(qmod).as_expr())

            # Form one right annihilator of both TN rows and h-offset rows.
            # The second h-offset vanishes on it by the TN quadratic.
            row=t0.applyfunc(residue)
            lam=(co(N)*s.Matrix([row[0,1],-row[0,0]])).applyfunc(e)
            br=basis.applyfunc(residue)
            w0=(br[:1,:]+u*br[1:,:]).applyfunc(e)
            v0=br[1:,:]
            ts=[co(Hn[0][j][OUTER,:]) for j in (0,1)]
            ms=[co(Hn[0][j][4:6,:])+beta.applyfunc(residue)*co(Dlt[0][j]) for j in (0,1)]
            middle=(ms[0].row_join(ms[1])*lam).applyfunc(e).T
            eta=H[1:,:].applyfunc(residue)
            p0,p2=[e((eta*lam[4*j:4*j+4,:])[0]) for j in (0,1)]
            wc=e(((w0*ts[0]).row_join(w0*ts[1])*lam)[0])
            vc=e(((v0*ts[0]).row_join(v0*ts[1])*lam)[0])
            B0=e((middle*(p0*w0[:,:2]+p2*w0[:,4:6]).T)[0])
            B1=e((middle*(p0*v0[:,:2]+p2*v0[:,4:6]).T)[0])
            resid=e(B0**2+wc*vc*B0-wc**2*B1)
            r0,r1=s.Poly(resid,u).nth(0),s.Poly(resid,u).nth(1)
            norm=r(r0*r0-r0*r1*qmod.nth(1)+r1*r1*qmod.nth(0))
            # Unit norm rules out every beta embedding and both TN directions.
            g=s.Poly(norm,d,modulus=P)
            assert g.gcd(p).is_one
            inv=g.invert(p)
            assert (g*inv).rem(p).is_one
            results.append(dict(sign=sign,tn_quadratic=str(q.as_expr()),
                                residue_lift_obstruction=str(resid),norm_mod_prime=str(norm),
                                norm_inverse_mod_prime=str(inv.as_expr())))
        out.append(dict(beta_factor=str(f.as_expr()),kernel_pivot=[ii,jj],signs=results))
    print(json.dumps(dict(inputs=[ch,rh,th,low,regular,cube],prime=P,i_image=I,
                          beta_eliminant=str(elim.as_expr()),cases=out),indent=2))


if __name__=='__main__':
    main()
