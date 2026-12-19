"""Bounded P05 control: restore form rows, then test the leading F->dual block."""
import json
from hashlib import sha256

from p05_doublet_dirac_quadratic_ward import form_euler, exact_kernel
from p05_doublet_dirac_quadratic_odd_square import sparse_vec
from p05_doublet_euler_dressed_ward import row_conditions
from p05_doublet_gauge_spin32 import Data, Fiber, Lift, ROOT, Z, eye, rank, s, simp, zero
from p05_six_silent_one_form_exact import dm, piv


def adj(A):
    return s.SparseMatrix(A.conjugate().T)


def root():
    return ROOT/'docs/11d-offshell-work/P05'


def old(D,gb,gf):
    rb,_=Fiber.time_section(D.B,gb[0],D.b0)
    rf,_=Fiber.time_section(D.F,gf[0],D.f0)
    B=rb[:,piv(rb)]; F=rf[:,piv(rf)]
    LB,LF=Lift(B),Lift(F)
    f=[simp(LF.coordinates(rf*x[0]*B)) for x in D.fb]
    b=[LB.coordinates(rb*x*F) for x in D.bf]
    raw=D.B*B
    assert (B.cols,F.cols)==(44,80)
    assert zero(raw[66:,:12]) and zero(raw[:66,12:])
    z=simp(adj(raw)*D.kb[0,0]*B)
    assert zero(z[:12,12:]) and zero(z[12:,:12])
    KB=s.diag(z[:12,:12]/2,z[12:,12:])
    K=simp(-2*adj(D.F*F)*D.kf[0]*F)
    assert rank(KB)==44 and rank(K)==80 and K==adj(K)
    assert all(zero(KB*y-adj(x)*K) for x,y in zip(f,b))
    assert all(y*x==4*eye(44) for x,y in zip(f,b))
    assert D.E.T*D.C*D.g[0]*D.E==4*eye(8)
    return B,F,f,b,K


def gauge_reciprocal(D):
    _,Kp,H,c=form_euler(D)
    assert c==1 and rank(H)==44
    check=0
    # eta active, lambda independent dual, J=[0,I;-I,0] across each sign pair.
    # Return on eta is zero. On lambda it reads minus the charge block.
    for q in range(8):
        wij=-eye(44).row_join(Z(44,352-44)) if q==0 else Z(44,352)
        if q:
            wij[:,44*q:44*(q+1)]=-eye(44)
        for K in Kp.values():
            E=s.kronecker_product(eye(8)[:,q],K)
            Em=s.kronecker_product(eye(8)[:,q],K.T)
            # Multiplication by J sends the eta transpose into the lambda slot.
            assert zero(K*wij+Em.T) and zero(K.T*wij+E.T)
            check+=2
    return Kp,dict(degree=0,active_eta_raw_dimension=352,independent_dual_raw_dimension=352,
                   paired_reciprocal_coefficient_checks=check,
                   return_lambda='negative charge-block extraction into old form, zero metric',
                   active_row='charge inclusion tensor literal paired form Hessian')


def gram(f):
    src=root()/'p05_doublet_form_only_common_gram_full-20261202.json'
    h=sha256(src.read_bytes()).hexdigest()
    assert h=='b17873923b2b943be41cd80e21b5a87205ada4004582ce7eb680699720a53dcc'
    z=json.loads(src.read_bytes())
    assert z['tuple_space_dim']==278 and z['mode']=='full'
    M=row_conditions([x[:,:12] for x in f]); N,_=exact_kernel(M)
    assert N.cols==278
    V=[N[80*i:80*(i+1),:].T for i in range(8)]
    w=z['result']['witness']
    G=s.SparseMatrix(278,278,{(i,j):s.sympify(c) for i,j,c in w['entries']})
    G=simp((G+adj(G))/2)
    assert G==adj(G)
    # X=(W,W^*), nondegenerate H=[[G,I],[I,0]], with the displayed inverse.
    # D and P go into the first X factor, so every X-H contraction below
    # is exactly the compressed G contraction.
    n=G.rows; U=eye(n); O=Z(n,n)
    HX=G.row_join(U).col_join(U.row_join(O))
    IX=O.row_join(U).col_join(U.row_join(-G))
    assert HX*IX==eye(2*n) and HX==adj(HX)
    return V,G,h


def main():
    D=Data(); gb,gf,_=D.gauge_coefficients()
    B,F,f,b,K=old(D,gb,gf)
    KP,recrip=gauge_reciprocal(D)
    A=simp(KP[0,0]*B[14:,12:])
    L=Lift(A)
    S=s.SparseMatrix(32,44,{(i,r):1 for i,r in enumerate(L.rr)})
    left=simp(L.inv*S)
    assert rank(A)==32 and left*A==eye(32)
    assert zero(KP[0,0]*gb[0][14:,2:])
    v,G,h=gram(f)
    fU=[x[:,12:] for x in f]
    p=[s.SparseMatrix.hstack(*[simp(-x*y*left) for y in fU]) for x in v]
    e=[s.kronecker_product(eye(8)[:,i],Z(44,12).row_join(A)) for i in range(8)]
    # All signs follow by conjugating both actual Euler images and return rows.
    Q=list(map(dm,v)); M=[dm(adj(x)) for x in v]; gd=dm(G)
    cold=[]; mixed=0
    for i in range(8):
        for j in range(8):
            assert (dm(p[i])*dm(e[j][:,12:])+Q[i]*dm(fU[j])).is_zero_matrix
            if i<=j:
                assert (Q[i]*dm(f[j])+Q[j]*dm(f[i])+dm(p[i])*dm(e[j])+dm(p[j])*dm(e[i])).is_zero_matrix
                mixed+=1
                t=4*eye(80)-f[i]*b[i] if i==j else -f[i]*b[j]-f[j]*b[i]
                q=M[i]*gd*Q[j]
                if i!=j:q=q+M[j]*gd*Q[i]
                assert (q+dm(K*t)).is_zero_matrix
                cold.append((i,j))
    # Old-F to lambda at leading order. Opposite Ward gives
    # f_lambda,X=(P_i^-)^T H, so its square cell is adj(P_i) G V_i.
    # Compress it by E_k^- to an actual form-input detector.
    witness=None
    for i in range(8):
        sd=dm(adj(p[i]))*gd*Q[i]
        r=4*eye(80)-f[i]*b[i]
        for k in range(8):
            test=dm(adj(e[k][:,12:]))*sd
            forced=dm(adj(fU[k])*K*r)
            assert (test-forced).is_zero_matrix
            if not test.is_zero_matrix:
                entry=sorted(test.to_Matrix().todok().items())[0]
                (u,z),val=entry
                # Show the obstruction is specific to the prescription:
                # moving this pair's term antisymmetrically clears this cell
                # in the selected square without changing the mixed sum.
                assert k!=i
                Ci_new=simp(v[i]*fU[k])
                pi=simp(p[i]+Ci_new*left*s.kronecker_product(eye(8)[:,k].T,eye(44)))
                pk=simp(p[k]-Ci_new*left*s.kronecker_product(eye(8)[:,i].T,eye(44)))
                assert (dm(pi)*dm(e[k])+dm(pk)*dm(e[i])-dm(p[i])*dm(e[k])-dm(p[k])*dm(e[i])).is_zero_matrix
                assert (dm(adj(e[k][:,12:]))*dm(adj(pi))*gd*Q[i]).is_zero_matrix
                rawform=simp(D.B[:,14:]*B[14:,12+u])
                rawf=simp(D.F*F[:,z])
                value=s.expand(val)
                witness=dict(square_charge=i,detector_charge=k,form_input_column=u,old_fermion_input_column=z,
                    literal_form_input=sparse_vec(rawform),literal_old_fermion_input=sparse_vec(rawf),
                    square_contracted_value=str(value),anticommutator_contracted_value=str(2*value),
                    forced_by_fixed_OO_and_slotwise_P=True,antisymmetric_P_change_can_clear_this_cell=True)
                break
        if witness:break
    assert witness
    print(json.dumps(dict(schema='p05-six-uncontracted-form-Euler-first-bracket-v1',common_relaxed_gram_sha256=h,
        reciprocal=recrip,time_form_euler_image_rank=32,time_constant_left_inverse_rows=L.rr,
        active_slot_return_factorizations=64,combined_even_mixed_pairs=mixed,combined_old_odd_pairs=len(cold),
        aux_even_pairing='nondegenerate hyperbolic enlargement H=[[G,I],[I,0]]; D,P use first factor',
        first_failed_block='degree-one old fermion to dual auxiliary odd square',literal_witness=witness,
        scope='specified P_i E_j=-D_i F_j on form slots, fixed old Ward kinetic, p=e0 only for closure; not arbitrary P or a completion'),indent=2))


if __name__=='__main__':main()
