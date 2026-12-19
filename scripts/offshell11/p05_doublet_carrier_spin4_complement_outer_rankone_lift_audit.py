"""Independent coefficient-lift proof for the rank-two outer-core branch."""
import argparse
from hashlib import sha256
import json

from p05_doublet_carrier_spin4_complement_extended16 import bind,mf,entries
from p05_doublet_carrier_spin4_complement_rank4 import flatten
from p05_doublet_carrier_spin4_returns import da,read
from p05_doublet_gauge_spin32 import s
from p05_six_silent_one_form_exact import dm


def mat(a,r,c):
    assert a.shape==(r*c,1)
    return dm(s.SparseMatrix(r,c,{divmod(i,c):a.domain.to_sympy(x) for (i,j),x in a.to_dok().items()}))


def normalize_linear(T):
    X=s.symbols('x:20')
    A=s.Matrix(2,6,X[:12]);H=s.Matrix(2,2,X[12:16])
    u=s.Matrix(1,2,X[16:18]);v=s.Matrix(1,2,X[18:20])
    C=[]
    for j,(a,lam) in enumerate(zip(T,(-1,1,-s.I,-s.I))):
        inj=s.SparseMatrix(2,1,{(j%2,0):1})
        C.extend(list(A*a.to_Matrix()-lam*H-inj*(u if j<2 else v)))
    R,b=s.linear_eq_to_matrix(C,X)
    B=dm(R);assert b==s.zeros(16,1) and B.rank()==16
    N=B.nullspace(divide_last=True).transpose()
    assert N.shape==(20,4) and (B*N).is_zero_matrix
    Ap=N.extract(list(range(12)),list(range(4)))
    assert Ap.rank()==4
    return B,N,[mat(Ap.extract(list(range(12)),[i]),2,6) for i in range(4)]


def main():
    p=argparse.ArgumentParser();p.add_argument('--out',required=True);p.add_argument('--matrix',required=True)
    a=p.parse_args()
    r,h=read('p05_doublet_carrier_spin4_complement_graph_core_no-20261202.json',
               '39ae07a405cd91d59d6e8d7f294c3a63ed9c7fbaa508d37d0593eb0608eb0e2d')
    w,hw=read('p05_doublet_carrier_spin4_complement_graph_core_no_matrix-20261202.json',r['certificate_matrix_sha256'])
    old,ho=read('p05_doublet_carrier_spin4_complement_outer_rankone_no-20261202.json',
                'decca67fb3eb2fce54ec7a18904fc610dfff11de4d4ea6b65ca1445a5c5b962b')
    sf,T,N,_=bind()
    core=sf[0];K=[k*T*N for k in core['K']];R=[da(k)*core['Si'] for k in K]
    G00=R[0]*K[0];G22=R[2]*K[2];G02=R[0]*K[2];G11=R[1]*K[1]
    for k,x in [('G00',G00),('G22',G22),('G02',G02)]:
        assert x==mf(6,6,w['core_matrices'][k])
    E=[R[a0]*mf(14,2,p0['B']) for p0 in w['V_and_B'] for a0 in (0,2)]
    L,N1,Ab=normalize_linear(E)
    half=G11.scalarmul(G11.domain.from_sympy(s.Rational(1,2)))
    g=[[half-G00,-G02],[-da(G02),half-G22]]
    pol=[]
    for Ai in Ab:
        for Aj in Ab:
            def b(i,j):return Ai*g[i][j]*da(Aj)
            q=b(0,0).hstack(b(0,1)).vstack(b(1,0).hstack(b(1,1)))
            assert q.shape==(4,4)
            pol.append(flatten(q))
    M=pol[0].hstack(*pol[1:])
    # Hermiticity of the rank-one-factor lift is checked explicitly.
    assert all(mat(pol[4*i+j],4,4)==da(mat(pol[4*j+i],4,4)) for i in range(4) for j in range(4))
    det=M.det()
    assert M.shape==(16,16) and det
    Q=dm(s.SparseMatrix(4,1,{(0,0):1,(3,0):1}))
    target=flatten(Q*da(Q))
    L0=M.inv()*target
    XX=mat(L0,4,4)
    assert M*L0==target and XX==da(XX) and XX.rank()==4
    # The other sign gives -XX, also rank four.
    arrays=dict(outer_T_j=[entries(a) for a in E],linearity_matrix=entries(L),complete_kernel=entries(N1),
                independent_A_basis=[entries(a) for a in Ab],literal_G11=entries(G11),
                rank_one_lift_linear_map=entries(M),target_q_outer_product=entries(Q*da(Q)),
                unique_Gaussian_lift_for_positive_sign=entries(XX))
    enc=json.dumps(arrays,separators=(',',':'))+'\n'
    receipt=dict(schema='p05-six-independent-outer-rankone-lift-audit-v1',
             source_graph_core_no_sha256=h,source_graph_core_matrix_sha256=hw,
             independent_other_rankone_receipt_sha256=ho,
             linear_shape=[16,20],linear_rank=16,lift_A_dimension=4,
             lift_matrix_rank=16,lift_matrix_determinant=str(M.domain.to_sympy(det)),
             target_lift_rank_both_signs=4,target_lift_determinant=str(XX.domain.to_sympy(XX.det())),
             actual_required_lift_rank=1,verified_no_go=True,
             certificate_matrix_sha256=sha256(enc.encode()).hexdigest(),
             scope='independent proof of the same rank-two outer branch obstruction, not an additional higher-rank result')
    with open(a.matrix,'w') as f:f.write(enc)
    with open(a.out,'w') as f:json.dump(receipt,f,indent=2);f.write('\n')


if __name__=='__main__':main()
