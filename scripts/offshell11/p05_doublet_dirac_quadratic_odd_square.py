"""First Ward-linked old odd-square gate for the fixed Dirac-dressed row."""
from hashlib import sha256
import json

from p05_doublet_dilatino_vector_candidate import bind
from p05_doublet_dirac_quadratic_ward import native_pairing, exact_kernel
from p05_doublet_euler_dressed_ward import row_conditions
from p05_doublet_gauge_spin32 import Data, Fiber, Lift, ROOT, eye, rank, s, simp, zero
from p05_six_silent_one_form_exact import dm, piv


def sparse_vec(v):
    return [[int(i), str(s.expand(x))] for (i,_),x in sorted(v.todok().items()) if x]


def exact_rank(A):
    return len(dm(A).rref(method='GJ')[1])


def kernel(A):
    q,pc=dm(A).rref(method='GJ')
    z=sorted(set(range(A.cols))-set(pc)); m=q.to_Matrix()
    out=eye(A.cols)[:,z]
    for j,i in enumerate(pc):
        out[i,:]=-m[j,z]
    assert zero(A*out)
    return out


def right_check(V,R):
    v=dm(V)
    q,rr=v.rref(method='GJ')
    n=exact_rank(R)
    a=exact_rank(V.col_join(R))
    if a==len(rr):
        return dict(projected_D_rank=len(rr),fixed_defect_rank=n,combined_row_rank=a,factors=True),None
    Q=q.to_Matrix()
    probes=[]
    for i in sorted(set(range(V.cols))-set(rr)):
        w=eye(V.cols)[:,i]
        for j,c in enumerate(rr):
            w[c]=-Q[j,i]
        out=simp(R*w)
        if not zero(out):
            probes.append((w,out))
    w,out=min(probes,key=lambda x:(len(x[0].todok()),len(x[1].todok())))
    assert zero(V*w) and not zero(out)
    return dict(projected_D_rank=len(rr),fixed_defect_rank=n,combined_row_rank=a,factors=False),(w,out)


def bind_problem():
    D=Data(); gb,gf,_=D.gauge_coefficients()
    rb,_=Fiber.time_section(D.B,gb[0],D.b0)
    rf,_=Fiber.time_section(D.F,gf[0],D.f0)
    B=rb[:,piv(rb)]; F=rf[:,piv(rf)]
    assert (B.cols,F.cols)==(44,80)
    LB,LF=Lift(B),Lift(F)
    f=[LF.coordinates(rf*x[0]*B) for x in D.fb]
    b=[LB.coordinates(rb*x*F) for x in D.bf]
    assert D.E.T*D.C*D.g[0]*D.E==4*eye(8)
    _,a,G=bind(D)
    _,_,Kp,Km,_,_=native_pairing(G)
    Ep=[simp(Kp[0]*x[0]*B) for x in a]
    Em=[simp(Km[0]*(x[0]*B).conjugate()) for x in a]
    fp=f; fm=[x.conjugate() for x in f]
    Mp=row_conditions([x.col_join(y) for x,y in zip(fp,Ep)])
    Mm=row_conditions([x.col_join(y) for x,y in zip(fm,Em)])
    assert all(zero(x+y.conjugate()) for x,y in zip(Ep,Em))
    Np,mods=exact_kernel(Mp)
    Nm=s.diag(*([s.diag(eye(80),-eye(32))]*8))*Np.conjugate()
    assert (dm(Mm)*dm(Nm)).is_zero_matrix and Np.cols==Nm.cols==96
    # Keep the literal form block in the normalization used by the earlier
    # B<-Y reciprocal. The old mixed Ward fixes the relative other scales.
    rawB=D.B*B
    assert zero(rawB[66:,:12]) and zero(rawB[:66,12:])
    kB=simp(rawB.conjugate().T*D.kb[0,0]*B)
    assert zero(kB[:12,12:]) and zero(kB[12:,:12])
    KB=s.diag(kB[:12,:12]/2,kB[12:,12:])
    K=simp(-2*(D.F*F).conjugate().T*D.kf[0]*F)
    assert rank(KB)==44 and rank(K)==80 and K.conjugate()==K.T
    assert all(zero(KB*y-x.conjugate().T*K) for x,y in zip(f,b))
    return D,F,f,b,Np,Nm,mods,K


def diag_overlap(Vs,Rs):
    ids=[dm(V).rref(method='GJ')[1] for V in Vs]
    cert=[]
    for i in range(len(Vs)):
        for j in range(i+1,len(Vs)):
            vi,vj=Vs[i][:,ids[i]],Vs[j][:,ids[j]]
            n=kernel(vi.row_join(-vj)); ni,nj=n[:vi.cols,:],n[vi.cols:,:]
            wi=eye(80)[:,ids[i]]*ni; wj=eye(80)[:,ids[j]]*nj
            assert zero(Vs[i]*wi-Vs[j]*wj)
            # The - evaluation matrices are the conjugates of the + matrices.
            qi=simp(wi.conjugate().T*Rs[i]*wi)
            qj=simp(wj.conjugate().T*Rs[j]*wj)
            diff=simp(qi-qj)
            cert.append(dict(charges=[i,j],intersection_dimension=n.cols,overlap_residual_rank=exact_rank(diff)))
            if not zero(diff):
                a,b=min(diff.todok(),key=lambda u:sum(len(v[:,u0].todok()) for v in (wi,wj) for u0 in u))
                iL,iR,jL,jR=wi[:,a].conjugate(),wi[:,b],wj[:,a].conjugate(),wj[:,b]
                vl=simp(Vs[i].conjugate()*iL); vr=simp(Vs[i]*iR)
                assert vl==simp(Vs[j].conjugate()*jL) and vr==simp(Vs[j]*jR)
                x=(iL.T*Rs[i]*iR)[0]; y=(jL.T*Rs[j]*jR)[0]
                assert s.expand(x-y)!=0
                chosen=dict(charges=[i,j],claimed_paired_Gram_values=[str(s.expand(x)),str(s.expand(y))],
                     nonzero_difference=str(s.expand(x-y)),common_minus_evaluation=sparse_vec(vl),
                     common_plus_evaluation=sparse_vec(vr),
                     old_preimages=[dict(minus=sparse_vec(u),plus=sparse_vec(v)) for u,v in ((iL,iR),(jL,jR))])
                return cert,chosen
    return cert,None


def main():
    D,F,f,b,Np,Nm,mods,K=bind_problem()
    results=[]; resultsm=[]; witnesses=[]; left=[]; bases=[]; targets=[]
    for i in range(8):
        vp=Np[112*i:112*i+80,:].T
        vm=Nm[112*i:112*i+80,:].T
        assert b[i]*f[i]==4*eye(44)
        r=4*eye(80)-f[i]*b[i]
        d,pair=right_check(vp,r)
        dm_,_=right_check(vm,r.conjugate())
        assert d==dm_
        results.append(d); resultsm.append(dm_)
        q=simp(-K*r)
        dl,_=right_check(vm,q.T)
        left.append(dl)
        bases.append(vp); targets.append(q)
        if pair:
            w,out=pair
            raw=simp(D.F*F*w)
            raw_out=simp(D.F*F*out)
            def rawvec(x):return [[i//32,i%32,y] for i,y in sparse_vec(x)]
            witnesses.append(dict(charge=i,old_quotient_input=sparse_vec(w),
               raw_old_vector_spinor_input=rawvec(raw),fixed_defect_output=sparse_vec(out),
               raw_fixed_defect_vector_spinor_output=rawvec(raw_out),
               mixed_D_evaluations_all_zero=True))
    assert not witnesses and all(x['factors'] for x in left)
    checks,witness=diag_overlap(bases,targets)
    assert witness, 'Continue full diagonal solve'
    paths=ROOT/'docs/11d-offshell-work/P05'
    pins={n:sha256((paths/n).read_bytes()).hexdigest() for n in (
       'p05_doublet_dirac_quadratic_ward-20261202.json','six-full-signed-boson-brackets-20261202.json')}
    print(json.dumps(dict(schema='p05-six-dirac-quadratic-old-odd-square-v1',
           source_receipts=pins,paired_tuple_dimensions=[Np.cols,Nm.cols],basis_rank_checks=mods,
           plus_defect_tests=results,minus_defect_tests=resultsm,paired_left_defect_tests=left,
           opposite_paired_old_kinetic_ranks=[44,rank(K)],
           paired_old_ward_ray_checks=8,
           old_kinetic_scales_relative_to_literal_euler=['1/2 metric','1 form','-2 fermion'],
           common_diagonal_Gram='inconsistent',diagonal_overlap_checks=checks,overlap_witness=witness,
           polarized_pairs='not reached',scope='fixed untilted old arrows and regular algebraic Ward return, arbitrary common indefinite auxiliary bilinear'),indent=2))


if __name__=='__main__':main()
