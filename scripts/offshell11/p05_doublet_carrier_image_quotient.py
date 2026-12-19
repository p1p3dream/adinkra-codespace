"""An image-preserving rank-260 constant external-covariant quotient."""
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json

from p05_doublet_dirac_quadratic_ward import form_euler
from p05_doublet_uncontracted_carrier_boost import exterior
from p05_doublet_dirac_quadratic_odd_square import kernel
from p05_doublet_gauge_spin32 import Data,EXT,Fiber,I,Lift,ROOT,UNIT,Z,eye,join,s,simp,tens,zero
from p05_six_full_signed_clifford_embedding import reduce_matrix,echelon
from p05_six_silent_one_form_exact import dm,piv

LES=list(combinations(range(5),2))
eta=(-1,1,1,1,1)


def invleft(A):
    l=Lift(A)
    sel=s.SparseMatrix(A.cols,A.rows,{(q,r):1 for q,r in enumerate(l.rr)})
    z=simp(l.inv*sel);assert zero(z*A-eye(A.cols))
    return z


def sparse_data(A):
    return [[int(i),int(j),str(s.expand(x))] for (i,j),x in sorted(A.todok().items()) if x]


def mk_kernel(D,H):
    A=Lift(D.A);Q=Lift(D.E)
    gam=[Q.coordinates(g*D.E) for g in D.g[:5]]
    lo=[eta[a]*g for a,g in enumerate(gam)]
    om=Q.coordinates(D.g[5]*D.g[6]*D.E)
    q4=kernel(om-I*eye(8));assert q4.cols==4
    gt=kernel(join(gam));assert gt.shape==(40,32)
    z=UNIT[:,5]+I*UNIT[:,6];w=UNIT[:,9]-I*UNIT[:,10]
    F=lambda v:simp(H*A.coordinates(tens(v)))
    v=[]
    for u in (z,w):
        for k in (7,8):
            m=sum((s.kronecker_product(lo[a],F([UNIT[:,a],UNIT[:,k],u])) for a in range(5)),Z(352,8))
            v.append(m)
    v[-1]=simp(v[-1]*q4)
    assert [x.cols for x in v]==[8,8,8,4]
    y=[]
    for u in (z,w):
        q=Z(352,40)
        for a,b in LES:
            zz=Z(8,40);zz[:,8*b:8*(b+1)]=lo[a];zz[:,8*a:8*(a+1)]=-lo[b]
            q+=s.kronecker_product(zz,F([UNIT[:,a],UNIT[:,b],u]))
        y.append(simp(q*gt))
    N=join(v+y); assert N.shape==(352,92)
    return N


def invariance(D,H,N,pi):
    L=dm(invleft(N))
    Nm=dm(N); P=dm(pi)
    for a,b in LES:
        T=s.SparseMatrix(11,11,{(a,b):eta[b],(b,a):-eta[a]})
        tau=D.g[a]*D.g[b]/2
        A=Lift(D.A).coordinates(exterior(T,EXT[3])*D.A)
        Q=Lift(D.E).coordinates(tau*D.E)
        B=-A.conjugate().T
        assert zero(B*H-H*A)
        R=dm(s.kronecker_product(Q,eye(44))+s.kronecker_product(eye(8),B))
        w=R*Nm
        assert (Nm*(L*w)-w).is_zero_matrix
        assert (P*w).is_zero_matrix
    return len(LES)


def check_ward(kp,gb,pi):
    # Coefficient gauge identity on the old raw form side. This proves
    # \pi(e_i tensor K)G=0 on each sign after applying the signed transports.
    checks=0
    for ks in combinations_with_replacement(range(5),3):
        r=Z(44,14)
        for a in set(ks):
            z=list(ks);z.remove(a)
            r+=kp[tuple(z)]*gb[a][14:,2:]
        assert zero(r)
        checks+=1
    p=dm(pi); pm=dm(pi.conjugate())
    c=0
    # The algebraic dual of the compressed active slot embeds by
    # the opposite-sign transpose. Keep the B<-dual sign explicit.
    for a in range(8):
        inn=s.kronecker_product(eye(8)[:,a],eye(44))
        bp=dm(-inn.T)*dm(pi.conjugate().T)
        bm=dm(-inn.T)*dm(pi.T)
        for k in kp.values():
            pp=p*dm(inn*k); mm=pm*dm(inn*k.T)
            assert (dm(k)*bp+mm.transpose()).is_zero_matrix
            assert (dm(k.T)*bm+pp.transpose()).is_zero_matrix
            c+=2
    return checks,c


def main():
    D=Data();gb,gf,_=D.gauge_coefficients()
    rb,_=Fiber.time_section(D.B,gb[0],D.b0)
    B=rb[:,piv(rb)]
    assert B.cols==44 and zero(D.B[66:,:14]*B[:14,12:]) and zero(B[:14,12:])
    _,kp,H,c=form_euler(D);assert c==1
    A=simp(kp[0,0]*B[14:,12:])
    E=s.kronecker_product(eye(8),A)
    N=mk_kernel(D,H)
    checks=[]
    for p in (1009,1013):
        j=next(a for a in range(p) if a*a%p==p-1)
        _,cols=echelon(reduce_matrix(N.row_join(E),p,j),p)
        assert len(cols)==348
        checks.append(dict(prime=p,i_image=j,joined_rank=len(cols)))
    # Independent columns of N and E with no intersection. A rational
    # quotient and chart left inverse then preserve arbitrary image returns.
    pi=kernel(N.T).T
    assert pi.shape==(260,352) and zero(pi*N)
    U=simp(pi*E)
    J=simp(E*invleft(U))              # the new return is P_i J at e0
    assert J.shape==(352,260) and zero(J*U-E)
    ng=invariance(D,H,N,pi)
    ngauge,nward=check_ward(kp,gb,pi)
    root=ROOT/'docs/11d-offshell-work/P05'
    files=('p05_doublet_uncontracted_carrier_boost-20261202.json',
           'p05_doublet_uncontracted_euler_raw_dual_verify-20261202.json')
    print(json.dumps(dict(schema='p05-six-carrier-image-only-constant-quotient-v1',
      source_receipts={f:sha256((root/f).read_bytes()).hexdigest() for f in files},
      charge_form_carrier_irrep_multiplicities={'S4':20,'R16':12,'R20':4},
      kernel_irrep_multiplicities={'S4':7,'R16':4,'R20':0},kernel_dimension=92,
      quotient_irrep_multiplicities={'S4':13,'R16':8,'R20':4},quotient_dimension=260,
      actual_image_dimension=256,kernel_image_intersection=0,e0_joined_rank_checks=checks,
      verified_external_Lie_generators=ng,raw_paired_form_gauge_coefficients=ngauge,
      raw_opposite_sign_Ward_coefficients=nward,
      raw_opposite_dual_inclusion='transpose of conjugate quotient',
      image_return_extension='P_i J, where J pi E=E exactly; inherits image returns of both factors',
      shaped_arrays={key:dict(shape=list(M.shape),entries=sparse_data(M)) for key,M in
                     [('kernel_N',N),('quotient_pi',pi),('time_section_J',J)]},
      scope='external covariant constant quotient, exact e0 image retention only; Ward B<-dual polynomial on untilted slice; no full closure'),indent=2))


if __name__=='__main__':main()
