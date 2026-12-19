"""Verify the PSD proof conventions and reject its fixed invisible-zero extension."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from p05_doublet_carrier_image_quotient_returns import array
from p05_doublet_carrier_spin4_complement_rank22_transfer import high_type
from p05_doublet_carrier_spin4_returns import da,read,root,zeros
from p05_doublet_gauge_spin32 import s
from p05_six_rank_two_box import polynomials,eval_numerators,verify
from p05_six_silent_one_form_exact import dm
from sympy.polys.matrices import DomainMatrix

CHART={'1,3':([14,15,16,20,21,23,24,26,27],25,29),
       '3,1':([14,15,16,17,18,21,22,24,25],23,27)}


def q(r):return F(str(r))
def upp(z):return abs(q(z.x))+abs(q(z.y))
def low(z):return max(abs(q(z.x)),abs(q(z.y)))


def rG(a):
    return str(a.domain.to_sympy(a.det()))


def norm(A):
    items={}
    for (i,j),v in A.to_dok().items():items[i]=items.get(i,F(0))+upp(v)
    return max(items.values(),default=F(0))


def mf(n,m,entries):
    return dm(array(dict(shape=(n,m),entries=entries)))


def vectorize(M):
    d=M.to_dok();z=M.domain.zero
    return ([q(d.get((i,i),z).x) for i in range(6)]+
            [q(d.get((i,j),z).x) for i in range(6) for j in range(i+1,6)]+
            [q(d.get((i,j),z).y) for i in range(6) for j in range(i+1,6)])


def box_audit(b,rr):
    verify()
    x=[s.Rational(v,b['center_den']) for v in b['center_num']]
    U=dm(s.SparseMatrix(20,12,{(2+i,i%12):1 for i in range(16)}))
    P=dm(s.SparseMatrix(12,2,{divmod(i,2):x[i]+s.I*x[24+i] for i in range(24)}))
    F0=U*P
    Z=dm(s.SparseMatrix(6,1,{(j,0):x[48+j]+s.I*x[54+j] for j in range(6)}))
    A=mf(14,14,rr['exact_inverse_S0'][0])
    K=[mf(14,20,m)*U for m in rr['kraus_14x20'][0]]
    vs=[k*P for k in K]
    V=vs[0].hstack(*vs[1:])
    d=dm(s.diag(*[s.Rational(1,v) for v in [4,4,2,2,4,4]]))
    c=d-da(V)*A*V-Z*da(Z)
    den,m,H=polynomials()
    t=b['center_den'];xx=np.array(b['center_num'],dtype=object)
    f0,gradient=eval_numerators(m,H,t,xx,list(range(60)))
    assert vectorize(c)==[F(int(v),2*den*t*t) for v in f0]
    assert np.array_equal(H,H.transpose(0,2,1))
    for j in range(60):
        J=zeros(6,6)
        if j<48:
            v=j%24
            dP=dm(s.SparseMatrix(12,2,{divmod(v,2):1 if j<24 else s.I}))
            v=[k*dP for k in K]; VV=v[0].hstack(*v[1:])
            C=da(VV)*A*V
            J=-C-da(C)
        else:
            dZ=dm(s.SparseMatrix(6,1,{((j-48)%6,0):1 if j<54 else s.I}))
            C=dZ*da(Z)
            J=-C-da(C)
        assert vectorize(J)==[F(int(k),den*t) for k in gradient[:,j]]
    rad=F(b['radius']);assert rad==F(1,10**20)
    minor=P.extract([1,5],[0,1])
    lo=low(minor.det())-2*rad*sum(upp(v) for v in minor.to_dok().values())-8*rad**2
    zlo=max(low(v) for v in Z.to_dok().values())-rad
    assert lo>0 and zlo>0
    return F0,dict(direct_center_polynomial_cells=36,direct_derivative_cells=2160,
                   center_minor_rows=[1,5],U_minor_abs_lower_bound=str(lo),
                   z_component_lower_bound=str(zlo),radius=str(rad),
                   proof_replayed=True,input_embedding='A,B,C,A; four invisible rows fixed zero')


def cell_bound(N,rc,T,mat):
    X=N.extract(rc[0],rc[1]);xi={i:u for u,i in enumerate(rc[0])};xj={j:v for v,j in enumerate(rc[1])}
    assert X.shape[0]==X.shape[1] and X.det()
    invnorm=norm(X.inv())
    d={}
    for (i,j),v in T.items():
        if i in xi and j in xj:d[i]=d.get(i,F(0))+v
    bound=max(d.values(),default=F(0))
    eta=invnorm*bound
    assert eta<1
    return X,dict(size=len(rc[0]),rows=rc[0],columns=rc[1],center_determinant=rG(X),
                  inverse_row_norm_upper_bound=str(invnorm),uniform_delta_row_norm_upper_bound=str(bound),
                  inverse_times_delta_upper_bound=str(eta),
                  result='nonsingular for every point in the verified root box')


def obstruction(ty,r,mat,U,rad):
    sec=r['isotypes'][ty];n=sec['adapted_size'];b=mat['blocks'][ty]
    old=mf(n,n,b['base'])
    det=next(x['fixed_minor'] for x in sec['nonzero_branch_fixed_minors']
             if x['allowed_nonzero_types']==['24','42'])
    ii=det['rows'];assert ii==det['columns'] and len(ii)==14
    chart,outside,col=CHART[ty]
    assert set(chart)<=set(ii) and outside in ii and outside not in chart and col not in ii
    H=U*da(U)
    eta=max(upp(v) for v in U.to_dok().values())
    hdelta=8*rad*eta+8*rad**2
    m={};D={};type_cells={};cross={}
    for k,p,v in b['transfer']:
        i,j=divmod(k,n);hi=mat['selected_high_rows'][p];t=high_type(hi)
        if i in ii and (j in ii or j==col):
            type_cells.setdefault((i,j),set()).add(t)
            assert t not in ('24','42'),(ty,i,j,t)
        if i in ii and j not in ii and t in ('24','42'):
            cross.setdefault(j,set()).add(t)
        if hi<296:continue
        u,w=divmod(hi-296,20);z=old.domain.from_sympy(s.sympify(v))
        d=H.to_dok().get((u,w),H.domain.zero)
        if d:m[i,j]=m.get((i,j),old.domain.zero)+z*d
        D[i,j]=D.get((i,j),F(0))+upp(z)*hdelta
    M=old+DomainMatrix.from_dok(m,old.shape,old.domain)
    assert M==da(M)
    A,I=cell_bound(M,(chart,chart),D,mat)
    N,J=cell_bound(M,(chart+[outside],chart+[col]),D,mat)
    ri={k:i for i,k in enumerate(ii)}
    other=[i for i in ii if i not in chart]
    T0=M.extract(other,chart)*A.inv()
    Y=M.extract(other,[col])-T0*M.extract(chart,[col])
    sd=Y.to_dok()[other.index(outside),0]
    assert low(sd)>100
    return dict(isotype=ty,detector_indices=ii,principal_chart=I,
                external_column=col,external_column_chiral_coefficients=0,
                outside_detector_row=outside,augmented_minor=J,
                center_cross_residual=str(M.domain.to_sympy(sd)),
                center_cross_residual_abs_lower_bound=str(low(sd)),
                nonscalar_detector_cross_columns_with_chiral_coefficients=sorted(cross),
                scalar_or_complement_coefficients_in_tested_cells=0,
                certified_rank_lower_bound=10,tensor_cap=9)


def main():
    p=argparse.ArgumentParser();p.add_argument('--out',required=True)
    a=p.parse_args()
    prep,hp=read('p05_doublet_carrier_spin4_complement_rank2_h33-20261202.json',
                 '27b7c483fa22607f880dd2b34eefa0ec9a1345c698011fd2b2f66a2e2de5b102')
    rr,hh=read('p05_doublet_carrier_spin4_complement_rank2_h33_matrix-20261202.json',prep['witness_matrix_sha256'])
    r,ht=read('p05_doublet_carrier_spin4_complement_joint_transfer-20261202.json',prep['source_transfer_receipt_sha256'])
    mat,hm=read('p05_doublet_carrier_spin4_complement_joint_transfer_matrix-20261202.json',r['witness_matrix_sha256'])
    bb=(root()/'six-rank-two-box-20261202.json').read_bytes()
    b=json.loads(bb)
    assert b['core_receipt']==hp
    U,info=box_audit(b,rr)
    out=[obstruction(t,r,mat,U,F(b['radius'])) for t in ('1,3','3,1')]
    result=dict(schema='p05-six-fixed-PSD-root-tensor-cross-obstruction-v1',
       certified_box_sha256=sha256(bb).hexdigest(),reduction_receipt_sha256=hp,reduction_matrix_sha256=hh,
       joint_transfer_receipt_sha256=ht,joint_transfer_matrix_sha256=hm,
       independent_contraction_audit=info,results=out,
       linear_cross_system='Y_outside - D_outside,chart * D_chart,chart^(-1) * Y_chart = 0; chiral variables subject to two spectator traces and forbidden zero',
       fixed_partial_trace_status='The obstruction is already present dropping both chiral partial trace restrictions. The chosen residual has no free chiral, scalar or Q-tensor-L coefficients.',
       scope='only this certified PSD root with invisible H33 coordinates fixed zero. No claim about alternate roots or invisible extensions.')
    with open(a.out,'w') as f:json.dump(result,f,indent=2);f.write('\n')


if __name__=='__main__':main()
