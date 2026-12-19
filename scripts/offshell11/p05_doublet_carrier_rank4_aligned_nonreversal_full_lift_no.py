"""Exclude the singular non-reversal lifts by a projective outer-quotient resultant."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from sympy.polys.rings import ring

from p05_doublet_carrier_rank4_aligned_outer_two_mixed_lift_no import P, I0, U0, mat, polyval, rref
from p05_doublet_carrier_rank4_aligned_slot_split_singular_finite import det
from p05_doublet_carrier_spin4_complement_extended16 import bind, mf
from p05_doublet_carrier_spin4_returns import da, read
from p05_doublet_gauge_spin32 import s


def null(A):
    red,piv=rref(A)
    free=[j for j in range(A.shape[1]) if j not in piv]
    N=np.zeros((A.shape[1],len(free)),dtype=np.int64)
    for j,k in enumerate(free):
        N[k,j]=1
        N[piv,j]=-red[:len(piv),k]
    assert not np.any(A@N%P)
    return N%P,piv


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out",type=Path,required=True)
    args=ap.parse_args()
    _, axh=read("p05_doublet_carrier_rank4_aligned_slot_split_singular_axes_no-20261202.json",
                 "df8b0424494894abba92ecda142275ebc80554afdb4e9e7d34a9a277dd7440d3")
    _, sph=read("p05_doublet_carrier_rank4_aligned_slot_split_atlas-20261202.json",
                 "44ec8512a649636b909678f511936d7072047c379896902043b9353fe6cf3d0c")
    al, ah=read("p05_doublet_carrier_rank4_aligned_aug_two_no-20261202.json",
                 "b39e8981937e351ea1f86ed6ec27b0639bd476a242dc7fb7b34aef997de07acc")
    g, gh=read("p05_doublet_carrier_rank3_low_mismatch_atlas-20261202.json",al["graph_atlas_sha256"])
    raw,rh=read("p05_doublet_carrier_rank3_cross_pencil_matrix-20261202.json",al["cross_arrays_sha256"])
    G=mf(16,16,g["coframe_inverse"]).to_Matrix()
    mu=mf(2,2,g["right_middle_change"]).to_Matrix()
    src, _, _, refs=bind()
    u=s.symbols("u")
    f=s.Poly.from_list(list(map(s.sympify,al["common_quartic"])),u,domain=s.QQ_I)
    assert f.degree()==4 and f.is_irreducible
    assert s.isprime(P) and I0**2 % P==P-1 and polyval(al["common_quartic"])==0
    Bs,Ds,Ts=[],[],[]
    for d,ch in zip(src,raw["individual"]):
        B0=mf(16,6,ch["base_cross_probes"]).extract(list(range(14)),list(range(6)))
        B=[G*(da(a.extract(list(range(14)),list(range(2,18))))*d["Si"]*B0).to_Matrix()
           for a in d["K"]]
        J=mf(14,6,ch["chiral_free_probes"])
        iz=[(mf(3,14,a)*J).to_Matrix() for a in ch["visible_invisible_factor_coefficients"]]
        iz=[iz[0][h,:].col_join(iz[1][h,:])/w for h,w in enumerate((4,2,4))]
        assert iz[1][:,:2]==s.I/2*s.eye(2) and iz[1][:,2:].is_zero_matrix
        assert B[1][4:12,2:].is_zero_matrix
        D=[iz[1][:,:2].inv()*iz[h][:,2:] for h in (0,2)]
        H=[B[h][:,2:]-B[1][:,:2]*d for h,d in zip((0,2),D)]
        assert all(M[[0,1,2,3,12,13,14,15],:].is_zero_matrix for M in H)
        assert all(iz[h][:,:2].is_zero_matrix and B[h][4:12,:2].is_zero_matrix for h in (0,2))
        Ts.append([M[6:12,:] for M in H])
        Bs.append(B)
        Ds.append(list(map(lambda x:mat(x),D)))
    A,B=Ts[0]
    assert Ts[1]==[B,A]
    T=A.row_join(B)
    assert T.rank()==6
    N,tpiv=null(mat(T))
    assert len(tpiv)==6

    g0=s.Matrix([[1,u]])
    F=s.zeros(4,16)
    for j,k,l in zip(range(4),(0,2,12,14),(g0,g0*mu,g0,g0*mu)):
        F[j,k:k+2]=l
    M=F*Bs[0][1][:,2:]
    mr=F*Bs[1][1][:,2:]
    assert (mr-s.eye(4)[::-1,:]*M).applyfunc(s.expand).is_zero_matrix
    assert s.Poly(M.det(method="domain-ge"),u,domain=s.QQ_I).monic()==f
    M=mat(M.subs(u,U0))
    n,mpiv=null(M)
    assert len(mpiv)==3
    k=np.array([polyval(x) for x in al["cases"][0]["left_kernel"]],dtype=np.int64)
    assert np.any(k) and not np.any(k@M%P)
    Bmod=[list(map(lambda x:mat(x.subs(u,U0)),[F*B[0][:,:2],F*B[2][:,:2]])) for B in Bs]

    R,r,t=ring("r,t",s.GF(P))
    lift=lambda A: np.array([R(int(x)%P) for x in A.flat],dtype=object).reshape(A.shape)
    left,right=np.array([R.one,r,R.zero,R.zero],dtype=object),np.array([R.zero,R.zero,R.one,t],dtype=object)
    a0,a1=R(int(k[0]))-R(int(k[1]))*t,R(int(k[2]))-R(int(k[3]))*r
    b0,b1=R(-int(k[3]))+R(int(k[2]))*t,R(-int(k[1]))+R(int(k[0]))*r
    RL=np.vstack([left@lift(M),right@lift(M)])
    RR=np.vstack([left[::-1]@lift(M),right[::-1]@lift(M)])
    h=np.array([a0,a1],dtype=object)@RL
    assert not any(h-np.array([b0,b1],dtype=object)@RR)
    hA,hB=h@lift(N[:4,:]),h@lift(N[4:,:])
    Q=hA[0]*hB[1]-hA[1]*hB[0]
    def value(P0,p,q,d,e):
        return sum(int(a)*p**(2-i)*q**i*d**(2-j)*e**j for (i,j),a in P0.items())%P

    slopes=[]
    profile=[]
    response=[]
    for i,(B,D) in enumerate(zip(Bmod,Ds)):
        L,Rt=left@lift(B[0]),right@lift(B[1])
        v=Rt-L if i==0 else Rt*r-L*t
        slopes.append(v)
        # Left slope zero gives two linear equations in r,t. Right slope zero
        # gives two linear equations after division by r*t in their reciprocals.
        if i==0:
            keys=[(1,0),(0,1),(0,0)]
        else:
            keys=[(0,1),(1,0),(1,1)]
        A0=np.array([[int(a.get(key,0))*(1 if j<2 else -1)
                      for j,key in enumerate(keys)] for a in v],dtype=np.int64)
        rr,piv=rref(A0)
        assert piv==[0,1]
        x,y=map(int,rr[:,2])
        point=(1,x,1,y) if i==0 else (x,1,y,1)
        q0=value(Q,*point)
        assert q0
        profile.append(dict(side=i, coefficient_minor=det(A0[:,:2]%P),
                            solved_coordinates=[x,y], homogeneous_TN_residue=q0))
        W=np.column_stack([(D[j]@n%P)[:,0] for j in ([0,1] if i==0 else [1,0])])
        d=det(W)
        assert d
        response.append(dict(direction_injection_minor=d, vector=list(v@lift(W))))
    qL,qR=[o.pop("vector") for o in response]
    determinant=qL[0]*qR[1]-qL[1]*qR[0]
    hcoord=a0*b1-a1*b0
    # hcoord=A(r)*t+B(r) has no fibre where both coefficients vanish.
    hmatrix=np.array([[int(hcoord.get((0,1),0)),int(hcoord.get((1,1),0))],
                      [int(hcoord.get((0,0),0)),int(hcoord.get((1,0),0))]],dtype=np.int64)%P
    mob=det(hmatrix)
    assert mob
    rv=s.symbols("r")
    A1=hmatrix[0,0]+int(hmatrix[0,1])*rv
    B1=hmatrix[1,0]+int(hmatrix[1,1])*rv

    def pullback(p):
        assert all(i<=2 and j<=2 for i,j in p)
        return s.Poly(sum(int(c)*rv**i*A1**(2-j)*(-B1)**j for (i,j),c in p.items()),
                      rv,modulus=P)

    pp,qq=pullback(Q),pullback(determinant)
    assert pp.degree()==qq.degree()==4
    res=int(s.resultant(pp,qq))%P
    assert res!=0
    receipt=dict(schema="p05-full-visible-four-aligned-singular-nonreversal-full-lift-no-v1",
                 axis_exclusion_sha256=axh,slot_split_sha256=sph,aligned_sha256=ah,coframe_sha256=gh,
                 literal_cross_sha256=rh,source=refs,split_prime=P,i_image=I0,graph_image=U0,
                 graph_quartic=al["common_quartic"],mismatch_nullspace_pivots=mpiv,TN_nullspace_pivots=tpiv,
                 rank_one_projected_profile_tests=profile, quotient_direction_injections=response,
                 h_coordinate_projectivity_minor=mob,h_coordinate_projectivity_coefficients=hmatrix.tolist(),
                 pulled_back_TN_coefficients=list(map(int,pp.all_coeffs())),
                 pulled_back_partner_coefficients=list(map(int,qq.all_coeffs())),
                 homogeneous_quartic_resultant=res,
                 scope="all singular non-reversal projected slot pairs with response ranks (2,2); necessary paired outer-quotient identities before metric")
    b=(json.dumps(receipt,indent=2)+"\n").encode()
    args.out.write_bytes(b)
    print(sha256(b).hexdigest())


if __name__=="__main__":
    main()
