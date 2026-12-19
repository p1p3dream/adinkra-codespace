"""One signed massless gravitino module and independent first-order component control."""
from hashlib import sha256
from itertools import combinations
import json

from p05_doublet_gauge_spin32 import Data, Fiber, Lift, ROOT, UNIT, EXT, I, eye, Z, gauge, join, met, nz, point, rank, s, tens, zero

PAULI=(s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-I],[I,0]]),s.diag(1,-1))
EPS=s.Matrix([[0,1],[-1,0]])


def independent(x):
    return x[:,list(x.rref()[1])]


def waves(D, p, gb, gf, g2, spatial_map):
    F=Fiber(D,p,gb,gf,g2)
    g=D.g
    # Of the two external spinor Cartan lines in weight +1, choose the
    # joint phase (+,-,-), i.e. the enhanced SU(3) weight of z1.
    j0,j1,j2=[g[i]*g[i+1] for i in (5,7,9)]
    eye32=eye(32)
    seedspin=join((j0-I*eye32).col_join(j1+I*eye32).col_join(j2+I*eye32).col_join(F.slash).nullspace())
    assert seedspin.cols==2
    screen=[spatial_map[i] for i in (2,3,4)]
    gamma=[sum((g[k]*v[k] for k in range(1,5)),Z(32,32)) for v in screen]
    restricted_gamma=join([u*seedspin for u in gamma])
    gkernel=join(restricted_gamma.nullspace())
    assert gkernel.cols==4
    raw32=s.kronecker_product(join(screen),seedspin)*gkernel
    f32=D.basisF.coordinates(raw32)
    assert zero(F.kf*f32) and zero(F.redF*f32-f32)
    even=independent(join([b*f32 for b in F.bf]))
    assert even.cols==6 and zero(F.kb*even)
    odd=independent(join([f32]+[a*even for a in F.fb]))
    assert odd.cols==6 and zero(F.kf*odd)
    G=s.SparseMatrix.vstack(*gamma)
    C=p[0]*(3*eye(96)-G*G.T)*s.kronecker_product(join(screen).T,eye(32))*F.fullF
    assert zero(G.T*C) and rank(C*odd)==4
    lB,lF=Lift(even),Lift(odd)
    op=[]
    for b,a in zip(F.bf,F.fb):
        b2=lB.coordinates(b*odd); a2=lF.coordinates(a*even)
        op.append(s.SparseMatrix.vstack(Z(6,6).row_join(b2),a2.row_join(Z(6,6))))
    charge=D.E.T*D.C*F.slash*D.E
    assert rank(charge)==rank(join([a.reshape(144,1) for a in op]))==4
    for i in range(8):
        for j in range(i,8):
            assert zero(op[i]*op[j]+op[j]*op[i]-2*charge[i,j]*eye(12))
    # Each spin-one direction must have the same multiplicity plane inside
    # the metric vector, three-form vector and dualized two-form families.
    z=UNIT[:,5]+I*UNIT[:,6]
    zw=[UNIT[:,7]-I*UNIT[:,8],UNIT[:,9]-I*UNIT[:,10]]
    H=[]; A=[]; T=[]
    for i,j,k in ((0,1,2),(1,2,0),(2,0,1)):
        u=screen[i]
        H.append(met(u*z.T+z*u.T).col_join(Z(165,1)))
        A.append(Z(66,1).col_join(tens([u,*zw])))
        T.append(Z(66,1).col_join(tens([screen[j],screen[k],z])))
    vec_rows=Lift(join(H+A+T)).coordinates(D.B*even)
    multplane=None
    for i in range(3):
        coef=vec_rows[[i,i+3,i+6],:]
        assert rank(coef)==2
        plane=join(coef.T.nullspace())
        assert plane.cols==1
        if multplane is None:multplane=plane
        else:assert zero(plane-multplane)
    holes=join(multplane.T.nullspace())
    partners=D.basisB.coordinates(join(H+A+T)*s.kronecker_product(holes,eye(3)))
    assert partners.cols==6 and rank(partners)==6
    lB.coordinates(partners)
    physical_links=[]
    for a in range(2):
        image=join([C*ff*partners[:,3*a:3*a+3] for ff in F.fb])
        assert rank(image)==4
        r,c=next((r,c) for (r,c),x in sorted(image.todok().items()) if s.expand(x))
        physical_links.append({'image_rank':rank(image),'charge':c//3,
            'screen_polarization':c%3,'detector_screen_slot':r//32,
            'detector_spin_row':r%32,'detector_value':str(s.expand(image[r,c]))})
    # No external graviton and no scalar output: all six are the two
    # external vector families, including the two-form Hodge polarization.
    # Character of the last two fermions follows from the four-dimensional
    # spin-3/2 image and the external screen spinor decomposition.
    return F,f32,even,odd,holes,multplane,op,physical_links


def old_gauge_ward(D):
    g=D.g; I32=eye(32)
    j0,j1,j2=(g[i]*g[i+1] for i in (5,7,9))
    eps=join((j0-I*I32).col_join(j1+I*I32).col_join(j2+I*I32).nullspace())
    assert eps.cols==4
    eta=[-1]+[1]*10
    checks=0; nonzero=[0,0]
    for j,b in enumerate(D.bf):
        row=D.E[:,j].T*D.C
        xi=s.SparseMatrix.vstack(*[eta[a]*row*g[a]*eps for a in range(11)])
        lam=s.SparseMatrix.vstack(*[-eta[a]*eta[c]*row*g[a]*g[c]*eps for a,c in EXT[2]])
        for m in range(5):
            h,A,f,_=gauge(UNIT[:,m])
            x=D.basisF.coordinates(f*eps)
            hp=h*xi; Ap=A*lam
            assert zero(D.B*b*x-hp.col_join(Ap))
            nonzero[0]+=int(not zero(hp)); nonzero[1]+=int(not zero(Ap))
            checks+=1
    assert nonzero[0] and nonzero[1]
    return {'literal_BF_gauge_coefficient_checks':checks,'nonzero_metric_and_form_parts':nonzero}


def dual_potential_control():
    """The required two-form component has nonzero curvature, not p wedge a."""
    star_tests=0
    indices=range(5)
    eta=[-1,1,1,1,1]
    for pp,screen in ((eye(5)[:,0]+eye(5)[:,1],[eye(5)[:,i] for i in (2,3,4)]),
                      (eye(5)[:,0]+eye(5)[:,2],[-eye(5)[:,1],eye(5)[:,3],eye(5)[:,4]])):
        for i,j,k in ((0,1,2),(1,2,0),(2,0,1)):
            a=screen[i]
            f=pp*a.T-a*pp.T
            abc=join([pp,screen[j],screen[k]])
            b=join([pp,pp,a]) # curvature of the polynomial candidate B=p wedge a
            for t in combinations(indices,3):
                m,n=[u for u in indices if u not in t]
                sign=(-1)**sum(x>y for x in t for y in (m,n))
                assert abc[list(t),:].det()==sign*eta[m]*eta[n]*f[m,n]
                assert b[list(t),:].det()==0
                star_tests+=1
            assert rank(abc)==3
    return {'Hodge_curvature_entries_checked':star_tests,
            'nonzero_tensor_polarizations_not_potential_gradients':6}


def internal_gamma():
    ii=s.eye(2)
    A=[ii]+[I*m for m in PAULI]
    gam=[Z(2,2).row_join(a).col_join(a.H.row_join(Z(2,2))) for a in A]+[s.diag(1,1,-1,-1)]
    omega=s.diag(EPS,EPS)
    for i,x in enumerate(gam):
        assert zero(x.T*omega-omega*x)
        for j,y in enumerate(gam):
            assert zero(x*y+y*x-2*int(i==j)*eye(4))
    return gam,omega


def source_control():
    """Flat quadratic block of hep-th/0406185 Appendix B, not an off-shell lift."""
    g,omega=internal_gamma()
    W=eye(4)[:,2]
    u=eye(4)[:,:2]
    # Appendix B.3, delta V ~ (bar psi_M + bar chi gamma_M/sqrt(3))
    # Gamma^i epsilon. Strip the common i/(2 sqrt(2)) factor only.
    b=s.SparseMatrix.vstack(*[W.T*omega*gg*u for gg in g[:4]])
    assert rank(b)==2 and b.H*b==2*eye(2) and zero(b.T*b)
    assert zero(W.T*omega*g[4]*u) and zero(W.T*omega*u)
    for j in range(2):
        gv=sum((b[i,j]*g[i] for i in range(4)),Z(4,4))
        assert zero(gv*u-W*(gv*u)[2,:])
        assert not zero(gv*u)
    p=s.Matrix(s.symbols('p0:5'))
    # Linearized local spinor gauge gives psi=p eta and chi=0.
    # For one independently nonzero external spinor pairing normalized to 1,
    # the two U labels already span the two independent longitudinal vectors.
    Q=s.kronecker_product(eye(5),b)
    G=s.kronecker_product(p,eye(2))
    assert zero(Q*G-s.kronecker_product(p,b))
    pp=p.subs(dict(zip(p,[1,1,0,0,0])))
    rhs=s.kronecker_product(pp,b)
    assert rank(rhs)==2
    bad=s.SparseMatrix(rhs)
    bad[2:4,:]=-bad[2:4,:]
    assert not zero(bad-rhs)
    # No frame/metric, dilaton or singlet vector generated at linear order:
    # the contractions are internal identities and W is symplectically
    # orthogonal to U. The cross gamma matrices map U to W, and on the
    # chosen complex W line restricted vector combinations stay on it.
    # Spacetime Clifford convention of Appendix A.2, independently of the
    # target gamma arrays. It has the opposite Clifford sign to those arrays.
    def block(x,y):return Z(2,2).row_join(x).col_join(y.row_join(Z(2,2)))
    gam=[block(-eye(2),-eye(2)),*[block(x,-x) for x in PAULI],s.diag(-I,-I,I,I)]
    eta=[-1,1,1,1,1]
    assert all(zero(gam[a]*gam[d]+gam[d]*gam[a]+2*int(a==d)*eta[a]*eye(4))
               for a in range(5) for d in range(5))
    def rs(v):
        return s.BlockMatrix([[sum((gam[a]*gam[k]*gam[c]*v[k] for k in range(5)
                                              if len({a,k,c})==3),Z(4,4))
                    for c in range(5)] for a in range(5)]).as_explicit()
    r0=rs(eye(5)[:,0]); rn=rs(pp)
    G0=s.kronecker_product(eye(5)[:,0],eye(4)); Gn=s.kronecker_product(pp,eye(4))
    assert zero(r0*G0) and zero(rn*Gn)
    assert rank(r0)==16 and rank(rn)==12   # gauge 4 + four spin-3/2 waves at null
    gamma_shift=s.SparseMatrix.vstack(*[eta[a]*gam[a] for a in range(5)])
    assert rank(r0*gamma_shift)==4
    null_defect=rank(rn*gamma_shift)
    assert null_defect==4
    # Positive compensator Ward control at the kinetic level only.
    assert zero(r0.row_join(-r0*gamma_shift)*gamma_shift.col_join(eye(4)))
    def up_strength(v,a):return v*a.T-a*v.T
    assert zero(up_strength(p,p))
    f=up_strength(pp,eye(5)[:,2])
    # B.3 source vector-to-Rarita and spin-half terms, with their common
    # coefficients stripped when computing ranks. No old-row fit is used.
    r=[]
    for a in range(5):
        t=sum((eta[a]*gam[a]*gam[j]*gam[k]*f[j,k] for j in range(5) for k in range(5)
               if len({a,j,k})==3),Z(4,4))
        t+=4*sum((gam[k]*f[a,k] for k in range(5)),Z(4,4))
        r.append(t)
    rr=s.SparseMatrix.vstack(*r)
    assert zero(rn*rr)
    scr=s.SparseMatrix.vstack(*r[2:5])
    G=s.SparseMatrix.vstack(*gam[2:5])
    tr=join(gam[2:5])
    P3=3*eye(12)+G*tr
    assert zero(tr*P3) and rank(P3*scr)==2
    spinhalf=sum((gam[j]*gam[k]*f[j,k] for j in range(5) for k in range(5) if j!=k), Z(4,4))
    assert rank(spinhalf)==2
    # Each vector has the ordinary Maxwell kernel modulo one gradient.
    metric=s.diag(*eta)
    maxwell=lambda v:metric*(v.T*metric*v)[0]-metric*v*v.T*metric
    d0=rank(sum((gam[a]*int(a==0) for a in range(5)),Z(4,4)))
    dn=rank(sum((gam[a]*pp[a] for a in range(5)),Z(4,4)))
    assert [rank(maxwell(eye(5)[:,0])),rank(maxwell(pp)),d0,dn]==[4,1,4,2]
    # Direct Rarita algebraic-spinor-shift obstruction in the first-order
    # action, rather than an assertion on a list of conformal components.
    bq=2*(5-1); fq=5*4-4+4
    return dict(primary='https://arxiv.org/abs/hep-th/0406185',
        source_equations=['(3.1)','(B.1)','(B.3)'],
        scope='one complex W line of a free five-dimensional on-shell component block, plus its reality partner',
        reduced_source_internal_vector_gauge_map=[[str(v) for v in row] for row in b.tolist()],
        nonzero_source_gauge_parameter_rank=rank(rhs),
        first_order_Rarita_ranks=[rank(r0),rank(rn)],
        gamma_shift_kinetic_residual_rank_on_timelike=rank(r0*gamma_shift),
        gamma_shift_kinetic_residual_rank_on_null=null_defect,
        gauge_compensator_kinetic_ward_control=True,
        independent_transverse_vector_to_RS_and_spinhalf_nonzero_ranks=[rank(P3*scr),rank(spinhalf)],
        physical_degrees_boson_fermion=[6,6],
        raw_nonnul_gauge_quotient_dimensions=[bq,fq],
        raw_nonnul_graded_dimension_gap=fq-bq,
        independently_verified_isolated_eight_charge_offshell_prepotential=False)


def main():
    D=Data(); gb,gf,g2=D.gauge_coefficients()
    unit=[UNIT[:,i] for i in range(11)]
    a=waves(D,point(1,1,0),gb,gf,g2,unit)
    # External orthogonal rotation e1->e2, e2->-e1, fixes z1, q=0.
    # Compare the same oriented vector coefficient plane in the rotated screen.
    p=[0]*11;p[0]=p[2]=1
    rot=list(unit);rot[1]=unit[2];rot[2]=-unit[1]
    # Fiber's spin detector is anchored at 2,3,4; use an independently
    # reconstructed oriented screen projector for this rotated holdout.
    b=waves(D,p,gb,gf,g2,rot)
    assert zero(a[4]-b[4]) and zero(a[5]-b[5])
    out=[]
    for name,result in (('primary',a),('rotated_holdout',b)):
        F,f32,B,Y,partners,plane,op,links=result
        qact=[j for j,q in enumerate(op) if not zero(q)]
        out.append(dict(name=name,momentum=list(map(int,F.p)),physical_dims=[B.cols,Y.cols],
                        spin32_rank=f32.cols,physical_charge_rank=4,nonzero_individual_charge_labels=qact,
                        both_vectors_to_spin32=links,
                        ordinary_spin32_seed_vectors=[nz(D.F*f32[:,j]) for j in range(f32.cols)]))
    print(json.dumps(dict(schema='p05-one-massless-gravitino-module-v1',
        inputs={k:sha256((ROOT/'docs/11d-offshell-work/P05'/k).read_bytes()).hexdigest() for k in
                ['p05_doublet_gauge_spin32-20261202.json']},
        vector_family_order=['metric','form_vector','screen_Hodge_two_form'],
        vector_partner_coefficients=[[str(v) for v in row] for row in a[4].tolist()],
        vector_multiplicity_plane_normal=[str(v) for v in a[5]],
        literal_root_cases=out,
        literal_Rarita_to_boson_gauge=old_gauge_ward(D),
        old_tensor_curvature_control=dual_potential_control(),
        action_source=source_control()),indent=2))

if __name__=='__main__':main()
