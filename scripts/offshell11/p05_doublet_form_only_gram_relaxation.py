"""Any quadratic form-only source: first common Gram comparison from metric inputs."""
import json
from hashlib import sha256

from p05_doublet_dirac_quadratic_odd_square import diag_overlap, exact_rank, right_check, sparse_vec
from p05_doublet_dirac_quadratic_ward import exact_kernel
from p05_doublet_euler_dressed_ward import row_conditions
from p05_doublet_gauge_spin32 import Data, Fiber, Lift, ROOT, eye, rank, s, simp, zero
from p05_six_silent_one_form_exact import dm, piv


def old():
    D=Data(); gb,gf,_=D.gauge_coefficients()
    rb,_=Fiber.time_section(D.B,gb[0],D.b0)
    rf,_=Fiber.time_section(D.F,gf[0],D.f0)
    B=rb[:,piv(rb)]; F=rf[:,piv(rf)]
    assert (B.cols,F.cols)==(44,80)
    LB,LF=Lift(B),Lift(F)
    f=[LF.coordinates(rf*x[0]*B) for x in D.fb]
    b=[LB.coordinates(rb*x*F) for x in D.bf]
    assert D.E.T*D.C*D.g[0]*D.E==4*eye(8)
    rawB=D.B*B
    assert zero(rawB[66:,:12]) and zero(rawB[:66,12:])
    kB=simp(rawB.conjugate().T*D.kb[0,0]*B)
    assert zero(kB[:12,12:]) and zero(kB[12:,:12])
    KB=s.diag(kB[:12,:12]/2,kB[12:,12:])
    K=simp(-2*(D.F*F).conjugate().T*D.kf[0]*F)
    assert rank(KB)==44 and rank(K)==80 and K.conjugate()==K.T
    assert all(zero(KB*y-x.conjugate().T*K) for x,y in zip(f,b))
    assert all(y*x==4*eye(44) for x,y in zip(f,b))
    return f,b,K


def main():
    f,b,K=old()
    M=row_conditions([a[:,:12] for a in f])
    N,mods=exact_kernel(M)
    Nminus=N.conjugate()
    assert (dm(M.conjugate())*dm(Nminus)).is_zero_matrix
    Vp=[N[80*j:80*(j+1),:].T for j in range(8)]
    Vm=[Nminus[80*j:80*(j+1),:].T for j in range(8)]
    defects=[4*eye(80)-x*y for x,y in zip(f,b)]
    targets=[simp(-K*v) for v in defects]
    charges=(0,1)
    contains=[]; individual=None
    for j in charges:
        right,fail_right=right_check(Vp[j],defects[j])
        left,fail_left=right_check(Vm[j],targets[j].T)
        contains.append(dict(charge=j,right=right,left=left))
        if fail_right or fail_left:
            bad,hit=fail_right or fail_left
            individual=dict(charge=j,side='right' if fail_right else 'left',
                            input=sparse_vec(bad),nonzero_defect_response=sparse_vec(hit))
            break
    if individual:
        pair_checks=[]; overlap=None; verdict='inconsistent: individual row-space factor failed'
    else:
        pair_checks,overlap=diag_overlap([Vp[j] for j in charges],[targets[j] for j in charges])
        verdict='inconsistent: first two diagonal equations conflict' if overlap else 'consistent on charges 0/1 only'
    p=ROOT/'docs/11d-offshell-work/P05/p05_doublet_dirac_quadratic_odd_square-20261202.json'
    assert sha256(p.read_bytes()).hexdigest()=='2ce2137dbe651f6ec7b70a346842bc499e32641513b83c80fab4111dec242309'
    print(json.dumps(dict(schema='p05-six-form-only-ward-gram-relaxation-v1',
        fixed_old_digest=sha256(p.read_bytes()).hexdigest(),metric_input_dimension=12,
        old_kinetic_scales=['1/2 metric','1 form','-2 fermion'],opposite_sign_basis='conjugate',
        metric_condition_shape=list(M.shape),metric_condition_rank_checks=mods,
        full_D_tuple_dimension=N.cols,projected_D_ranks=[exact_rank(x) for x in Vp],
        paired_factor_checks=contains,individual_witness=individual,diagonal_overlap_checks=pair_checks,
        overlap_witness=overlap,verdict=verdict,
        scope='arbitrary form-only quadratic auxiliary rows, fixed old arrows and gauges, regular paired Ward setup, zero tilt'),indent=2))


if __name__=='__main__':main()
