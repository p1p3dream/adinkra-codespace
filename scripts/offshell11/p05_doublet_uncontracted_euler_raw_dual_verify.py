"""Direct substitution on the 352 raw dual rows, using existing saved corrections."""
import json
from hashlib import sha256

from p05_doublet_dirac_quadratic_ward import form_euler
from p05_doublet_uncontracted_euler_first_bracket import adj, gram, old, root
from p05_doublet_gauge_spin32 import Data, Lift, Z, eye, rank, s, simp, zero
from p05_six_silent_one_form_exact import dm


def main():
    path=root()/'p05_doublet_uncontracted_euler_dual_full-20261202.json'
    blob=path.read_bytes(); h=sha256(blob).hexdigest()
    assert h=='8071cd4ba4cfba75c8f0ae0cc0710e98ebe80a79d2f51b4c298908305bdcdf48'
    rec=json.loads(blob); assert rec['mode']=='full'
    coords=rec['result']['witness']['entries']; assert len(coords)==33574
    C={(i,k):{} for i in range(8) for k in range(8)}
    for i,k,r,c,w in coords:
        assert i<k and (r,c) not in C[i,k]
        C[i,k][r,c]=s.sympify(w)
        C[k,i][r,c]=-s.sympify(w)
    C={x:dm(s.SparseMatrix(278,32,ma)) for x,ma in C.items()}

    d=Data(); gb,gf,_=d.gauge_coefficients()
    B,F,f,b,K=old(d,gb,gf); V,G,digest=gram(f)
    assert rec['common_gram_sha256']==digest
    _,kp,_,_=form_euler(d)
    A=simp(kp[0,0]*B[14:,12:])
    Achart=Lift(A)
    L=simp(Achart.inv*s.SparseMatrix(32,44,{(i,j):1 for i,j in enumerate(Achart.rr)}))
    assert left_inverse(A,L) and Achart.rr==list(range(12,44))
    assert rank(A)==32 and zero(kp[0,0]*gb[0][14:,2:])
    L=dm(L)
    U=eye(278); O=Z(278,278)
    H=dm(G.row_join(U).col_join(U.row_join(O)))
    vp=list(map(dm,V)); fo=list(map(dm,f))
    Dplus=[x.vstack(dm(Z(278,80))) for x in vp]
    HD=[H*x for x in Dplus]
    E=[dm(s.kronecker_product(eye(8)[:,k],Z(44,12).row_join(A))) for k in range(8)]
    P=[]
    for i in range(8):
        blocks=[(-vp[i]*dm(f[k][:,12:])*L).vstack(C[i,k]*L) for k in range(8)]
        P.append(blocks[0].hstack(*blocks[1:]))
    assert all(p.shape==(556,352) for p in P)
    pa=[dm(adj(p.to_Matrix())) for p in P]
    count=0
    for i in range(8):
        for j in range(i,8):
            even=Dplus[i]*fo[j]+Dplus[j]*fo[i]+P[i]*E[j]+P[j]*E[i]
            assert even.is_zero_matrix,(i,j,'restored mixed')
            # Direct uncontracted output. No multiplication by E_k or quotient
            # extraction on these output rows.
            odd=pa[i]*HD[j]
            if i!=j:odd=odd+pa[j]*HD[i]
            assert odd.shape==(352,80) and odd.is_zero_matrix,(i,j,'raw dual')
            count+=1
    print(json.dumps(dict(schema='p05-six-uncontracted-euler-raw-dual-substitution-v1',
        saved_correction_sha256=h,common_gram_sha256=digest,time_euler_image_rank=32,
        raw_aux_dual_rows=352,old_fermion_columns=80,even_mixed_identities=count,
        raw_dual_identities=count,raw_dual_scalar_cells=count*352*80,
        nonzero_raw_dual_residuals=0,opposite_sign='conjugate',
        scope='saved pure-time witness only; no projection on the raw dual output, no solve'),indent=2))


def left_inverse(A,L):
    return L*A==eye(32)


if __name__=='__main__':main()
