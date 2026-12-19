"""Fixed Nishino-Rajpoot gravity/matter form-to-spinor rows on the signed sector."""
from hashlib import sha256
from itertools import combinations_with_replacement
import json

from p05_doublet_gauge_spin32 import (
    AXES, EXT, I, MTR, ROOT, Data, Fiber, Lift, Z, eye, join, rank, s, simp, zero,
)
from p05_doublet_four_partner_locality import EX5, ETA, interior5, wedge5
from p05_omega_native_charge_anchor import Frame
from p05_six_silent_one_form_exact import evaluate_arrows, ns, piv


def row(a,t):
    """Coefficient of p_a in the ordered component (d C)_t."""
    assert len(t)==len(set(t))==4
    if a not in t:
        return Z(1,231)
    i=t.index(a); rest=t[:i]+t[i+1:]
    k=i+sum(x>y for i,x in enumerate(rest) for y in rest[i+1:])
    return s.SparseMatrix(1,231,{(0,66+EXT[3].index(tuple(sorted(rest)))):(-1)**k})


def bind(D):
    F=Frame(); assert F.E==D.E
    # Mostly-plus Clifford and chosen upper volume +i. No target fit enters.
    G=[I*m for m in F.G]
    assert s.prod(G,start=eye(4))==I*eye(4)
    assert all(zero(G[a]*G[b]+G[b]*G[a]-2*int(a==b)*ETA[a]*eye(4))
               for a in range(5) for b in range(5))
    # Match the external translation bilinear i C gamma^a in (2.4).
    C=-I*F.J
    assert all(I*C*m==b for m,b in zip(G,F.B))
    R={}
    for a in AXES:
        copies=[]
        for u,internal in ((5,(5,9,10)),(9,(5,6,9))):
            tags=[tuple((t,1) for t in [(*v,7,u) for v in EX5[2]]),
                  tuple((t,1) for t in [(*v,8,u) for v in EX5[2]]),
                  tuple((t,1) for t in [(*v,u) for v in EX5[3]]),
                  tuple(((b,*internal),I/2) for b in range(5)),
                  tuple(((b,7,8,u),1) for b in range(5))]
            copies.append([simp(s.SparseMatrix.vstack(*(c*row(a,t) for t,c in tag))*D.B) for tag in tags])
        R[a]=copies
    aout=[]
    for j in range(8):
        e=F.F.inv()[:,j]
        def J(t):
            m=s.prod([G[i] for i in t],start=eye(4))
            return s.SparseMatrix.diag(m,m)*e
        g=[join([J(t) for t in EX5[k]]) for k in (1,2,3)]
        # (3.22), with chi'=sqrt(3) chi, A^0,A^1,phi scaled by sqrt(2).
        # Antisymmetric sums give factors 2!,3! in sorted coordinates.
        maps={}
        for a in AXES:
            v=[]
            for F0,F1,H,S,P in R[a]:
                chi=-g[1]*F0+I*g[2]*H-3*I*g[0]*S/2
                lam=-g[1]*F1-I*g[0]*P
                v.extend((chi,lam))
            maps[a]=simp(s.SparseMatrix.vstack(*v))
        aout.append(maps)
    return R,aout,G


def test_gauge(gb,R,A):
    ct=[0,0]
    for a,b in combinations_with_replacement(AXES,2):
        # Check all curvatures, not only the contractions that survive.
        for j in range(2):
            for k in range(5):
                z=R[a][j][k]*gb[b]
                if a!=b:z=z+R[b][j][k]*gb[a]
                assert zero(z)
                ct[0]+=1
        for c in A:
            z=c[a]*gb[b]
            if a!=b:z=z+c[b]*gb[a]
            assert zero(z)
            ct[1]+=1
    return ct


def embedding(D,gb,gf,R,A):
    rb,_=Fiber.time_section(D.B,gb[0],D.b0)
    rf,_=Fiber.time_section(D.F,gf[0],D.f0)
    b=rb[:,piv(rb)]; y=rf[:,piv(rf)]
    u=b*ns((D.B*b)[:len(MTR),:])
    assert u.cols==32 and b.cols==44 and y.cols==80
    input_rank=rank(s.SparseMatrix.vstack(*(v*u for x in R[0] for v in x)))
    assert input_rank==u.cols
    sy=Lift(y)
    old=[sy.coordinates(rf*a[0]*u) for a in D.fb]
    new=[simp(v[0]*u) for v in A]
    oldrank=rank(join(old)); newrank=rank(join(new))
    n,r,h,odd,even=evaluate_arrows([f.col_join(v) for f,v in zip(old,new)])
    assert oldrank==80 and r>oldrank
    return dict(pure_form_inputs=n,native_curvature_readout_rank_on_inputs=input_rank,
                old_generated_odd=oldrank,standalone_new_generated_odd=newrank,
                augmented_generated_odd=r,rank_A_on_ker_H=r-oldrank,exact_simple_Hom_dimensions=h,
                stacked_odd_rank=odd,stacked_even_rank=even,odd_injection_passes=odd==r,
                even_injection_passes=even==n)


def spectrum(D, gb, R, G):
    ktime=s.Matrix([1,0,0,0,0]); knull=s.Matrix([1,1,0,0,0])
    sig=s.diag(*ETA)
    rec=[]
    for k in (ktime,knull):
        g1=k; g2=wedge5(k,1)
        k1=interior5(k,2)*g2
        k2=interior5(k,3)*wedge5(k,2)
        q=(k.T*sig*k)[0]
        Dk=sum((v*m for v,m in zip(k,G)),Z(4,4))
        assert zero(k1*g1) and zero(k2*g2) and zero(Dk**2-q*eye(4))
        rec.append([rank(k1),rank(g1),rank(k2),rank(g2),int(q!=0),rank(Dk)])
    assert rec==[[4,1,6,4,1,4],[1,1,3,4,0,2]]
    # Entire OLD pure-form null space, not just handpicked transverse seeds.
    rb,_=Fiber.time_section(D.B,gb[0]+gb[1],D.b0)
    bb=rb[:,piv(rb)]
    B=bb*ns((D.B*bb)[:len(MTR),:])
    K=D.kb[(0,0)]+D.kb[(0,1)]+D.kb[(1,1)]
    U=B*ns(K*B)
    rows=[]; images=[]
    for cr0,cr1 in zip(R[0],R[1]):
        cur=[simp((r+t)*U) for r,t in zip(cr0,cr1)]
        assert all(zero(interior5(knull,n)*f) for n,f in zip((2,2,3),cur[:3]))
        # d sigma and d phi need only be parallel to p; p^2=0 then gives Euler.
        assert all(zero(wedge5(knull,1)*v) and zero(knull.T*sig*v) for v in cur[3:])
        images.append([rank(y) for y in cur]); rows.extend(cur)
    r=rank(s.SparseMatrix.vstack(*rows))
    assert r==U.cols==22 and images==[[3,3,3,1,1],[3,3,3,1,1]]
    return dict(euler_and_gauge_ranks_at_time_and_null=rec,
                ranks_order=['Maxwell Euler','Maxwell gauge','tensor Euler','tensor gauge','scalar Euler','Dirac per 4'],
                literal_old_form_null_waves=U.cols,native_readout_rank_on_those_waves=r,
                individual_curvature_readout_ranks_per_cartan_copy=images,
                native_boson_waves_per_copy=11,native_dilatino_plus_gaugino_waves_per_copy=8,
                extra_odd_waves_if_appended_with_native_kinetic=16,algebraic_auxiliary_spinors=0)


def main():
    D=Data(); gb,gf,_=D.gauge_coefficients()
    R,A,G=bind(D)
    checks=test_gauge(gb,R,A)
    emb=embedding(D,gb,gf,R,A)
    spec=spectrum(D,gb,R,G)
    dig=sha256((ROOT/'docs/11d-offshell-work/P05/six-tensor-metric-envelope-20261202.json').read_bytes()).hexdigest()
    print(json.dumps(dict(schema='p05-six-nishino-rajpoot-form-spinor-projection-v1',
        source='https://arxiv.org/pdf/hep-th/0011066v2',equations=['2.1','2.4','3.19','3.20','3.22'],
        external_translation_bilinear_checks=5,
        prior_tensor_envelope_receipt_sha256=dig,
        source_rows='Nishino-Rajpoot dilatino and one matter gaugino on each of two signed Cartan copies',
        curvature_labels=['dC_ab7u','dC_ab8u','dC_abcu','internal scalar gradient','dC_a78u'],
        six_axis_gauge_checks_curvature_and_new_rows=checks,embedding=emb,native_spectrum=spec,
        scope='native action only on the zero-tilt slice; six-axis curvature pullback descends but no native finite-tilt identification, reciprocal solve or auxiliary completion'),indent=2))


if __name__=='__main__':main()
