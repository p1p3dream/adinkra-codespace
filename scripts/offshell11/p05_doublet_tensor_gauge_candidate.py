"""Fixed Kugo-Ohashi tensor gauge rows on ordinary three-form inputs."""
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json

from p05_doublet_gauge_spin32 import AXES, EXT, I, ROOT, UNIT, Data, Fiber, Lift, eye, Z, join, rank, s, simp, tens, zero
from p05_doublet_four_partner_locality import wedge5, interior5, star5
from p05_omega_native_charge_anchor import Frame
from p05_doublet_vector_linear_candidate import measure_generated
from p05_six_new_fermion_support import simple_bounds
from p05_doublet_projector_commutant import basis_cols

P5=list(combinations(range(5),2))
ETA=s.diag(-1,1,1,1,1)


def bind_source(D):
    F=Frame()
    assert F.E==D.E and s.prod(F.G,start=eye(4))==eye(4)
    z=UNIT[:,5]+I*UNIT[:,6]; w=UNIT[:,9]-I*UNIT[:,10]
    internal=[tens([z,w.conjugate(),w]),tens([z,z.conjugate(),w])]
    sigma_slots=[(5,9,10),(5,6,9)]
    raw=[]
    for u,t,ss in zip((5,9),internal,sigma_slots):
        i=EXT[3].index(ss); c=t[i,0]
        assert c==-2*I
        src=s.SparseMatrix(11,231,{(k,66+EXT[3].index((a,b,u))):1
                                for k,(a,b) in enumerate(P5)}|{(10,66+i):1/c})
        raw.append(src)
    read=[M*D.B for M in raw]
    out=[]; at_time=[]
    J=F.F.inv()
    for j in range(8):
        eps=J[:,j]
        def dbl(k):return s.SparseMatrix.diag(k,k)
        src={}
        for a in AXES:
            if a==7:
                src[a]=Z(16,58);continue
            # Fujita-Ohashi Appendix A: native metric is -ETA, same lower epsilon.
            # Raising three indices changes the old star by a minus sign.
            H=-star5(3)*wedge5(eye(5)[:,a],2)
            # KO (2.2): flat background, alpha=1, Zsigma=0 on the section.
            # The sum over sorted pairs accounts for the factor of two
            # from the antisymmetric contraction in gamma^{ab} B_ab.
            b=join([-dbl(F.G[m]*F.G[n])*eps/2 for m,n in P5])*H
            scalar=-dbl(F.G[a])*eps/2
            M=b.row_join(scalar)
            src[a]=simp((M*read[0]).col_join(M*read[1]))
            if a==0:
                T=b.row_join(Z(8,1)); S=Z(8,10).row_join(scalar)
                at_time.append(tuple(simp((V*read[0]).col_join(V*read[1])) for V in (T,S)))
        out.append(src)
    return read,out,internal,F,at_time


def gauges(D,gb,read,L):
    for a in AXES:
        for A in read:
            # Scalar uses purely internal 5,6,9,10.
            assert zero((A*gb[a])[10:,:])
    n=0
    for j in range(8):
        for a,b in combinations_with_replacement(AXES,2):
            R=L[j][a]*gb[b]
            if a!=b:R=R+L[j][b]*gb[a]
            assert zero(R)
            n+=1
    return n


def section_and_tests(D,read,L,at_time,gb,gf):
    rB,_=Fiber.time_section(D.B,gb[0],D.b0)
    rF,_=Fiber.time_section(D.F,gf[0],D.f0)
    B=rB[:,list(rB.rref()[1])]
    F=rF[:,list(rF.rref()[1])]
    S=Lift(F)
    f=[S.coordinates(rF*u[0]*B) for u in D.fb]
    a=[simp(t[0]*B) for t in L]
    # Only the old form restriction comes first. Its old joint arrow sees
    # 80 independent odd coordinates; take an explicit exact relation.
    u=join(B[:14,:].nullspace())
    H=join([x*u for x in f])
    A=join([x*u for x in a])
    r=rank(H); ra=rank(H.col_join(A))
    assert r==80 and ra>r
    piv=basis_cols(H)
    W=H[:,piv].inv()
    rt=simp(A-A[:,piv]*W*H)
    detrow,j=next((i,j) for (i,j),v in sorted(rt.todok().items()) if v)
    n=eye(H.cols)[:,j]
    xy=-W*H[:,j]
    for i,k in enumerate(piv):n[k]=n[k]+xy[i]
    assert zero(H*n) and not zero(A*n)
    separated=[join([x[q]*B*u for x in at_time]) for q in (0,1)]
    assert zero(A-separated[0]-separated[1])
    rel={'old_generated_rank':r,'augmented_generated_rank':ra,
         'A_on_old_form_relation_kernel_rank':ra-r,
         'tensor_scalar_restricted_ranks_on_old_relation_kernel':[rank(H.col_join(V))-r for V in separated],
         'relation_column_zero_based':j,'new_detector_row_zero_based':detrow,
         'new_detector_value':str(s.expand((A*n)[detrow])),
         'tensor_scalar_witness_entries':[str(s.expand((V*n)[detrow])) for V in separated],
         'old_kernel_relation_sparse':[[int(i),str(s.expand(v))] for (i,_),v in sorted(n.todok().items()) if s.expand(v)]}
    U=join(s.SparseMatrix.vstack(*a).nullspace())
    # The dA2 and sigma pieces alone have no other ordinary inputs at pure time.
    support=s.SparseMatrix.vstack(*[wedge5(eye(5)[:,0],2)*V[:10,:]*B for V in read],
                                 *[V[10:,:]*B for V in read])
    assert zero(support*U) and rank(support)==B.cols-U.cols==14
    oldsilent=[simp(x*U) for x in f]; sr=rank(join(oldsilent))
    simple_silent=[simple_bounds(oldsilent,p,sr) for p in (1009,1013)]
    assert simple_silent[0]==simple_silent[1]
    joined=[x.col_join(y) for x,y in zip(f,a)]
    gen=rank(join(joined))
    cases=[measure_generated(joined,p,gen) for p in (1009,1013)]
    silent_bound=8*sum(simple_silent[0])
    assert silent_bound<sr and all(c['maximal_carrier_rank_bound']<gen for c in cases)
    return dict(pure_form=rel,common_silent_inputs=U.cols,source_ordinary_support_rank=14,old_rank_on_silent=sr,
        silent_simple_Hom_upper_bounds=simple_silent[0],
        max_stacked_rank_on_silent_bound=silent_bound,
        full_section_generated_rank=gen,augmented_embedding_checks=cases,
        shared_fixed_arrow_embedding_excluded=True)


def spectrum(D,read,internal,F):
    p=s.Matrix(s.symbols('p0:5'))
    delta=(p.T*ETA*p)[0]
    G=wedge5(p,2)
    # Source after regular removal of the large auxiliary tensor in 6.8/6.14:
    # H^2 and (d sigma)^2, with no BF constraint setting H=0.
    T=interior5(p,3)*G
    slash=sum((x*g for x,g in zip(p,F.G)),Z(4,4))
    assert zero(T*wedge5(p,1)) and zero(slash**2+delta*eye(4))
    out=[]
    for k in ((1,0,0,0,0),(1,1,0,0,0)):
        at=dict(zip(p,k))
        rk=[rank(T.subs(at)),rank(wedge5(k,1)),rank(s.Matrix([[delta.subs(at)]])),rank(slash.subs(at))]
        out.append(rk)
    assert out==[[6,4,1,4],[3,4,0,2]]
    P=s.Matrix([1,1,0,0,0])
    K=D.kb[(0,0)]+D.kb[(0,1)]+D.kb[(1,1)]
    keep=[]
    for j,u in enumerate((UNIT[:,5]+I*UNIT[:,6],UNIT[:,9]-I*UNIT[:,10])):
        v=tens([UNIT[:,2],UNIT[:,3],u])
        wv=Z(66,1).col_join(v)
        sv=Z(66,1).col_join(internal[j])
        xx=D.basisB.coordinates(wv);yy=D.basisB.coordinates(sv)
        assert zero(K*xx) and zero(K*yy)
        x=read[j]*xx;y=read[j]*yy
        q=x[:10,:]
        assert not zero(wedge5(P,2)*q) and zero(interior5(P,3)*wedge5(P,2)*q)
        assert y[10]==1
        keep.append(dict(tensor_curvature_nonzero=True,old_scalar_unit=str(y[10]),literal_old_Euler_zero=True))
    return dict(flat_parent='KO 6.8/6.14, shifted large-tensor mass term eliminated',
        tensor_K_gauge_scalar_K_Dirac_K_ranks=out,
        q0_tensor_scalar_waves_per_copy=[3,1],q0_propagating_spinor_waves_per_copy=4,
        old_tensor_and_scalar_polarizations_retained_by_these_source_equations=keep,
        scope='source spectrum at zero tilt; an independent propagating tensor spinor is not an algebraic extension of the old action')


def main():
    D=Data();gb,gf,_=D.gauge_coefficients()
    read,L,H,F,at_time=bind_source(D)
    n=gauges(D,gb,read,L)
    report=section_and_tests(D,read,L,at_time,gb,gf)
    spec=spectrum(D,read,H,F)
    d=ROOT/'docs/11d-offshell-work/P05'
    p1=d/'six-new-fermion-support-20261202.json'
    print(json.dumps(dict(schema='p05-tensor-gauge-native-form-rows-v1',
        source='https://arxiv.org/pdf/hep-th/0208082v3',
        source_conventions='https://arxiv.org/pdf/hep-th/0104130v2#page=22',
        source_equations=['2.2','4.14','4.15','6.6','6.8','6.14'],
        prior_support_receipt_sha256=sha256(p1.read_bytes()).hexdigest(),
        ordinary_native_sources=['C_(mu nu 5) + (i/2) C_(5 9 10), on the z1 weight',
            'C_(mu nu 9) + (i/2) C_(5 6 9), on the bar(z3) weight'],
        six_axis_gauge_coefficient_checks=n,tests=report,actual_curvature_spectrum=spec,
        conditional_scope='fixed old eight-charge ordinary section; no independent central-charge extension or kinetic completion asserted'),
        indent=2))


if __name__=='__main__':main()
