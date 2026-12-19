"""Exact lifted-core contradiction for the rank-one outer, zero middle branch."""
import argparse
from hashlib import sha256
from p05_doublet_carrier_spin4_complement_extended16 import entries
from p05_doublet_carrier_spin4_returns import read
from p05_doublet_carrier_spin4_complement_extended16 import mf
from p05_doublet_carrier_spin4_complement_rank4 import flatten
from p05_doublet_carrier_spin4_returns import da
from p05_six_silent_one_form_exact import dm
from sympy import I,Matrix,eye,diag,zeros,sympify,S
import json,pathlib
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--out',required=True,type=pathlib.Path)
args=parser.parse_args()
def pinned(prefix,digest):
    root,_=read(prefix+'-20261202.json',digest)
    return read(prefix+'_matrix-20261202.json',root['certificate_matrix_sha256'])
atlas,atlas_hash=pinned('p05_doublet_carrier_spin4_complement_plane_atlas',
    '48e7c36f193146561555c21edac6b7015c4da5a6d2e80d2e35f1aa5fa2a9862b')
raw,raw_hash=pinned('p05_doublet_carrier_spin4_complement_graph_core_no',
    '39ae07a405cd91d59d6e8d7f294c3a63ed9c7fbaa508d37d0593eb0608eb0e2d')
j=atlas['block_data'][0]
assert j['isotype']=='1,3'
G={k:mf(6,6,v).to_Matrix() for k,v in j['G00_G22_G02_G11'].items()}
R=[mf(6,14,a).to_Matrix()[:,:8] for a in j['R0_R1_R2']][::2]
B=[mf(14,2,pair['B']).to_Matrix()[:8,:] for pair in raw['V_and_B']]
visible=[mf(14,6,pair['V']).to_Matrix()[:8,:] for pair in raw['V_and_B']]
T=[r*b for b in B for r in R];lam=[-1,1,-I,-I]
gram=G['00'].row_join(G['02']).col_join(G['02'].H.row_join(G['22']))
for k,V0 in enumerate(visible):
    rhs=Matrix.vstack(lam[2*k]*eye(6),lam[2*k+1]*eye(6))
    assert Matrix.vstack(*[r*V0 for r in R])==gram*rhs
M=Matrix.hstack(*[lam[0]*T[k]-lam[k]*T[0] for k in (1,2,3)])
assert dm(M).rank()==6 and dm(M).to_Matrix()==mf(6,6,raw['six_column_annihilator']).to_Matrix()
def Z(i):
 A=zeros(2,6);A[i//6,i%6]=1;return A
def op(A):
 return Matrix.vstack(*(A*t for t in T)).reshape(16,1)
C=Matrix.hstack(*[op(Z(i)) for i in range(12)])
def free(i):
 F=zeros(4,2);F[i//2,i%2]=1; H=F[:2,:];u=F[2,:];v=F[3,:];e=eye(2)
 return Matrix.vstack(*[lam[j]*H+e[:,j%2]*([u,v][j//2]) for j in range(4)]).reshape(16,1)
D=Matrix.hstack(*[free(i) for i in range(8)]);L=dm(D).transpose().nullspace().to_Matrix()
Ns=dm(L*C).nullspace(divide_last=True).to_Matrix()
basis=[Ns.row(i).reshape(2,6) for i in range(Ns.rows)]
assert len(basis)==4 and dm(D).rank()==8 and dm(L*C).rank()==8 and (L*C*Ns.T).is_zero_matrix
q=Matrix([1,0,0,1]);g0=G['11']/2-G['00'];g2=G['11']/2-G['22'];g02=-G['02']
def core(A,B):
 return (A*g0*B.H).row_join(A*g02*B.H).col_join((A*g02.H*B.H).row_join(A*g2*B.H))
lc=Matrix.hstack(*[core(A,B).reshape(16,1) for A in basis for B in basis]);target=(q*q.H).reshape(16,1)
V=dm(lc); Y=dm(target)
assert V.shape==(16,16) and V.rank()==16
sol=(V.inv()*Y).to_Matrix().reshape(4,4)
assert V*dm(sol.reshape(16,1))==Y and sol==sol.H and dm(sol).rank()==4
rep=dict(graph_source_matrix_sha256=raw_hash,atlas_source_matrix_sha256=atlas_hash,
    ordered_channel_scalars=list(map(str,lam)),annihilator_det=str(M.det()),
    normalized_basis_order='A is 2x6 row major; lift columns (i,j) row-major, core vector 4x4 row major',
    residual_quotient=entries(dm(L)),normalized_plane_linear_equations=entries(dm(L*C)),
    four_plane_basis_rows=entries(dm(Ns)),core_lift_map=entries(V),
    unique_lift_for_positive_target=entries(dm(sol)),unique_lift_rank=4,
    conclusion='Outer rank-one, middle-zero branch impossible for either sign: the unique lifted coefficient matrix has rank four rather than one. Fixed c=0 and archived tensor transfer.')
blob=(json.dumps(rep,indent=2)+'\n').encode()
args.out.write_bytes(blob)
print(sha256(blob).hexdigest())
