"""Direct check of the saved image returns on all 260 compressed raw dual rows."""
from hashlib import sha256
import json

from p05_doublet_carrier_image_quotient import invleft
from p05_doublet_dirac_quadratic_ward import form_euler
from p05_doublet_uncontracted_euler_first_bracket import adj,gram,old,root
from p05_doublet_gauge_spin32 import Data,Z,eye,s,simp
from p05_six_silent_one_form_exact import dm


def array(obj):
    ent={(r,c):s.sympify(v) for r,c,v in obj['entries']}
    assert len(ent)==len(obj['entries'])
    return s.SparseMatrix(*obj['shape'],ent)


def main():
    p=root()/'p05_doublet_carrier_image_quotient-20261202.json'
    a=p.read_bytes(); pq=sha256(a).hexdigest()
    assert pq=='b747c0b8f95634edb03715b73b7138f44a9506614831edcb35e8dddc1399d047'
    q=json.loads(a)['shaped_arrays']
    pi=array(q['quotient_pi']); js=array(q['time_section_J'])
    assert pi.shape==(260,352) and js.shape==(352,260)
    p=root()/'p05_doublet_uncontracted_euler_dual_full-20261202.json'
    a=p.read_bytes(); pc=sha256(a).hexdigest()
    assert pc=='8071cd4ba4cfba75c8f0ae0cc0710e98ebe80a79d2f51b4c298908305bdcdf48'
    rec=json.loads(a);assert rec['mode']=='full'
    C={(i,k):{} for i in range(8) for k in range(8)}
    for i,k,b,u,x in rec['result']['witness']['entries']:
        assert i<k and (b,u) not in C[i,k]
        x=s.sympify(x);C[i,k][b,u]=x;C[k,i][b,u]=-x
    Cd={a:dm(s.SparseMatrix(278,32,v)) for a,v in C.items()}

    d=Data();gb,gf,_=d.gauge_coefficients()
    B,F,f,b,K=old(d,gb,gf)
    V,G,h=gram(f); assert h==rec['common_gram_sha256']
    _,kp,_,_=form_euler(d)
    A=simp(kp[0,0]*B[14:,12:])
    E=s.kronecker_product(eye(8),A)
    image=simp(pi*E)
    L=dm(invleft(image))
    assert (dm(js)-dm(E)*L).is_zero_matrix
    assert (L*dm(image)-dm(eye(256))).is_zero_matrix
    Y=[dm(pi*s.kronecker_product(eye(8)[:,k],Z(44,12).row_join(A))) for k in range(8)]
    I0=eye(278); O=Z(278,278)
    H=dm(G.row_join(I0).col_join(I0.row_join(O)))
    vd=list(map(dm,V)); fd=list(map(dm,f))
    D=[v.vstack(dm(Z(278,80))) for v in vd]
    HD=[H*x for x in D]
    P=[];pres=0
    for i in range(8):
        x=[(-vd[i]*dm(f[k][:,12:])).vstack(Cd[i,k]) for k in range(8)]
        Pl=x[0].hstack(*x[1:])*L
        assert Pl.shape==(556,260)
        for k in range(8):
            assert (Pl*Y[k] - dm(Z(556,12)).hstack(x[k])).is_zero_matrix
            pres+=1
        P.append(Pl)
    # Ward from compressed active to old dual after conjugate-transpose
    # identification; verify matrices, not just Euler-image contractions.
    z=[dm(adj(p.to_Matrix())) for p in P]
    n=0
    for i in range(8):
        for j in range(i,8):
            a=D[i]*fd[j]+D[j]*fd[i]+P[i]*Y[j]+P[j]*Y[i]
            assert a.is_zero_matrix,(i,j,'mixed')
            c=z[i]*HD[j]
            if i!=j:c=c+z[j]*HD[i]
            assert c.shape==(260,80) and c.is_zero_matrix,(i,j,'uncontracted compressed dual')
            n+=1
    print(json.dumps(dict(schema='p05-six-compressed-raw-image-returns-v1',
        quotient_sha256=pq,saved_return_sha256=pc,saved_gram_sha256=h,
        exact_ordered_image_identities=pres,exact_mixed_identities=n,
        exact_raw_dual_identities=n,raw_dual_shape=[260,80],raw_dual_scalar_cells=n*260*80,
        nonzero_raw_dual_residuals=0,opposite_signed_block='complex conjugate',
        scope='pure-time re-extension and B-to-X mixed / old-F-to-dual only; no active-to-dual or further-momentum test'),indent=2))


if __name__=='__main__':main()
