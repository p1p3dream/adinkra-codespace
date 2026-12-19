"""Constant covariant compression obstruction from one actual external boost."""
from hashlib import sha256
from itertools import combinations_with_replacement
import json

import numpy as np
from p05_doublet_dirac_quadratic_ward import form_euler
from p05_doublet_uncontracted_euler_first_bracket import gram,old,root
from p05_doublet_dirac_quadratic_odd_square import kernel
from p05_doublet_gauge_spin32 import Data,EXT,Lift,Z,eye,rank,s,simp,zero
from p05_six_silent_one_form_exact import dm
from p05_six_full_signed_clifford_embedding import reduce_matrix,echelon


def exterior(T,labels):
    loc={t:i for i,t in enumerate(labels)}
    js={}
    for (a,b),v in T.todok().items():js.setdefault(b,[]).append((a,v))
    d={}
    for j,idx in enumerate(labels):
        for r,b in enumerate(idx):
            for a,v in js.get(b,[]):
                t=idx[:r]+(a,)+idx[r+1:]
                if len(set(t))!=len(t):continue
                k=loc[tuple(sorted(t))]
                x=v*(-1)**sum(x>y for u,x in enumerate(t) for y in t[u+1:])
                d[k,j]=d.get((k,j),0)+x
    return s.SparseMatrix(len(labels),len(labels),d)


def boost(D,gb,kp):
    # J=(Gamma^0 Gamma^1)/2 fixes [J,Gamma(p)]=Gamma(Tp)
    # with T e0=e1 and T e1=e0.
    T=s.SparseMatrix(11,11,{(0,1):1,(1,0):1})
    J=D.g[0]*D.g[1]/2
    assert zero(J.T*D.C+D.C*J)
    Q=Lift(D.E).coordinates(J*D.E)
    for a in range(5):
        x=sum((T[b,a]*D.g[b] for b in range(5)),Z(32,32))
        assert zero(J*D.g[a]-D.g[a]*J-x)
        m=D.E.T*D.C*D.g[a]*D.E
        assert zero(Q.T*m+m*Q+D.E.T*D.C*x*D.E)
    C=Lift(D.A).coordinates(exterior(T,EXT[3])*D.A)
    L=Lift(D.L2).coordinates(exterior(T,EXT[2])*D.L2)
    K=-C.conjugate().T                  # action on opposite-weight form dual
    for a in range(5):
        ga=gb[a][14:,2:]
        rhs=sum((T[b,a]*gb[b][14:,2:] for b in range(5)),Z(44,14))
        assert zero(C*ga-ga*L-rhs)
    d={k:Z(44,44) for k in kp}
    for (a,b),M in kp.items():
        for i,j in ((a,b),(b,a)):
            for k in range(5):
                ab=tuple(sorted((j,k)))
                d[ab]+=T[i,k]*M
    assert all(zero(K*v-v*C-d[ab]) for ab,v in kp.items())
    rho=simp(s.kronecker_product(Q,eye(44))+s.kronecker_product(eye(8),K))
    assert rho.shape==(352,352)
    return rho


def returns(V,F,A,c):
    LA=Lift(A)
    sel=s.SparseMatrix(32,44,{(i,j):1 for i,j in enumerate(LA.rr)})
    l=simp(LA.inv*sel)
    assert l*A==eye(32) and LA.rr==list(range(12,44))
    lm=dm(l)
    vals={(i,k):{} for i in range(8) for k in range(8)}
    for i,k,r,u,x in c:
        z=s.sympify(x); vals[i,k][r,u]=z; vals[k,i][r,u]=-z
    plus=[]
    for i in range(8):
        v=dm(V[i])
        parts=[(-v*dm(F[k][:,12:])*lm).vstack(dm(s.SparseMatrix(278,32,vals[i,k]))*lm) for k in range(8)]
        plus.append(parts[0].hstack(*parts[1:]))
    return plus


def main():
    r=root()
    cor=r/'p05_doublet_uncontracted_euler_dual_full-20261202.json'
    h=sha256(cor.read_bytes()).hexdigest()
    assert h=='8071cd4ba4cfba75c8f0ae0cc0710e98ebe80a79d2f51b4c298908305bdcdf48'
    raw=r/'p05_doublet_uncontracted_euler_raw_dual_verify-20261202.json'
    hd=sha256(raw.read_bytes()).hexdigest()
    assert hd=='5fbbf602eb8a8a4c66f07d7b8c05498e115c34399bdb6d624809ad8cab991c36'
    cs=json.loads(cor.read_bytes())['result']['witness']['entries']
    D=Data();gb,gf,_=D.gauge_coefficients()
    B,_,f,_,_=old(D,gb,gf);V,_,_=gram(f)
    _,kp,_,_=form_euler(D)
    A=simp(kp[0,0]*B[14:,12:]); assert rank(A)==32
    P=returns(V,f,A,cs)
    rho=boost(D,gb,kp)
    # Get exact lower bounds via mod p. The number of columns with nonzero
    # support supplies independent exact upper bounds in this certificate.
    a=P[0].vstack(*P[1:])
    b=a*dm(rho)
    blocks=[a.to_Matrix(),b.to_Matrix()]
    support=[set(j for _,j in x.todok()) for x in blocks]
    checks=[]
    for p in (1009,1013):
        j=next(j for j in range(p) if j*j%p==p-1)
        x,y=[reduce_matrix(v,p,j) for v in blocks]
        _,pc=echelon(x,p)
        _,qc=echelon(np.vstack((x,y)),p)
        checks.append(dict(prime=p,i_image=j,joint_return_rank=len(pc),
                           return_plus_boost_rank=len(qc)))
    upper0=len(support[0]);upper1=len(support[0]|support[1])
    r0=checks[0]['joint_return_rank']; r1=checks[0]['return_plus_boost_rank']
    assert all((q['joint_return_rank'],q['return_plus_boost_rank'])==(r0,r1) for q in checks)
    prim=checks[0]['prime']; im=checks[0]['i_image']
    _,prow=echelon(reduce_matrix(blocks[0],prim,im).T,prim)
    assert len(prow)==r0
    N=dm(kernel(a.extract(prow,range(352)).to_Matrix()))
    assert N.shape==(352,352-r0) and (a*N).is_zero_matrix
    assert r1>260
    print(json.dumps(dict(schema='p05-six-active-constant-covariant-compression-boost-v1',
       saved_correction_sha256=h,raw_return_receipt_sha256=hd,required_active=260,
       required_stable_kernel=92,active_raw=352,aux_even_retained=556,
       certified_action={'charge_spin_Lie_generator':'Gamma^0 Gamma^1/2',
                           'old_form_generator':'exterior cube of T',
                           'Euler_dual_generator':'minus transpose of opposite signed form generator',
                           'carrier':'charge generator tensor I + I tensor Euler-dual generator',
                           'charge_axis_checks':5,'gauge_axis_checks':5,
                           'paired_Euler_coefficient_checks':15},
       modular_witnesses=checks,
       joint_return_rank_at_e0=r0,e0_return_kernel_dimension=352-r0,
       joint_rank_upper_certificate='exact kernel basis verified on all returns',
       return_support_upper_bounds=[upper0,upper1],
       one_boost_row_span_lower_bound=r1,stable_return_kernel_upper_bound=352-r1,
       conclusion='constant covariant compression preserving saved returns is impossible',
       scope='one actual external boost suffices; no bound on changed returns or gauge resolutions'),indent=2))


if __name__=='__main__':main()
