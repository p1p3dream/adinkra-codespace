"""Exact interval left-null certificates at the certified shared 16-square root."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json

import numpy as np
from scipy.linalg import qr

from p05_doublet_carrier_spin4_complement_extended16 import bind,quadratic_data
from p05_doublet_carrier_spin4_complement_gram import kron
from p05_doublet_carrier_spin4_complement_rank4 import flatten,obj_m
from p05_doublet_carrier_image_quotient_returns import array
from p05_doublet_carrier_spin4_returns import da,read,zeros
from p05_doublet_gauge_spin32 import s,eye
from p05_six_silent_one_form_exact import dm

CHART={'1,3':[15,16,20,21,23,24,25,26,27],
       '3,1':[14,15,17,18,21,22,23,24,25]}


def mf(n,m,E):return dm(array(dict(shape=(n,m),entries=E)))
def q(v):return F(str(v))
def abs1(z):return abs(q(z.x))+abs(q(z.y))


def norm(A):
    ans={}
    for (i,j),v in A.to_dok().items():ans[i]=ans.get(i,F(0))+abs1(v)
    return max(ans.values(),default=F(0))


def condnorm(weights,rows,cols):
    cc=set(cols);acc={}
    for (i,j),v in weights.items():
        if i in rows and j in cc:acc[i]=acc.get(i,F(0))+v
    return max(acc.values(),default=F(0))


def direct(x,P):
    return [c+sum(v*x[i]*x[j] for (i,j),v in d.items()) for c,d in P]


def refine(seed,cover,P,steps=3):
    # Certified contraction map, not a new nonlinear solve.
    x=[F(k,seed['center_denominator']) for k in seed['center_numerators']]
    center=x[:]
    R=F(cover['radius'])
    lip=F(cover['contraction_bound'])
    H=[[F(k,seed['preconditioner_denominator']) for k in l] for l in seed['preconditioner_numerators']]
    scale=10**24
    for _ in range(steps):
        f=direct(x,P)
        w=[sum(v*y for v,y in zip(row,f)) for row in H]
        for j,t in zip(seed['free_indices'],w):x[j]=F(round(scale*(x[j]-t)),scale)
        assert max(abs(a-b) for a,b in zip(x,center))<F(cover['radius'])
        R=lip*R+F(1,2*scale)
    return x,R


def center_high(T,N,x):
    Y=dm(s.SparseMatrix(6,2,{divmod(i,2):s.Rational(x[i])+s.I*s.Rational(x[14+i]) for i in range(12)}))
    U=T*N*Y
    H=U*da(U)
    return H,8*max(abs1(v) for v in U.to_dok().values())


def branch(typ,k,transfer,r,trace,high,hvariation,rows,replay=None):
    b=transfer['blocks'][typ];n=r['isotypes'][typ]['adapted_size']
    assert n==30
    J=CHART[typ]
    A=[i for i in rows if i not in J];E=sorted(set(range(n))-set(rows))
    assert len(A)==7 and len(E)==14
    big=J+A
    ri={i:p for p,i in enumerate(big)};ei={i:p for p,i in enumerate(E)}
    S=mf(n,n,b['base'])
    const={};coeff={};weights={}
    hmap=high.to_dok()
    for ij,c,v in b['transfer']:
        i,j=divmod(ij,n);c=transfer['selected_high_rows'][c];t=S.domain.from_sympy(s.sympify(v))
        if c>=296:
            a,b=divmod(c-296,20);p=hmap.get((a,b),S.domain.zero)
            if p:const[i,j]=const.get((i,j),S.domain.zero)+t*p
            weights[i,j]=weights.get((i,j),F(0))+abs1(t)*hvariation
        elif c<288:
            # Only this tensor's associated chiral appears, and only its
            # 144 known coordinates (trace restriction separately).
            assert i not in ri or j not in ri
            if i in ri and j in ei:
                assert c//144==k
                coeff[14*ri[i]+ei[j],c%144]=t
    from sympy.polys.matrices import DomainMatrix
    S0=S+DomainMatrix.from_dok(const,S.shape,S.domain)
    raw=DomainMatrix.from_dok(coeff,(224,144),S.domain)
    C_Raw=raw.vstack(trace)
    cp=list(C_Raw.rref(method='GJ')[1])
    assert len(cp)==48
    # Any raw cross columns with partial trace attached factor through these
    # same 48 spanning columns, before the algebraic chart is used.
    CA=raw.extract(list(range(126,224)),cp)
    CJ=raw.extract(list(range(126)),cp)
    CR=trace.extract(list(range(16)),cp)
    P0=S0.extract(J,J)
    W0=S0.extract(A,J)
    I0=P0.inv();L0=W0*I0
    delta_p=condnorm(weights,J,J)
    pin=norm(I0)*delta_p
    assert pin<1
    dL=(condnorm(weights,A,J)+norm(L0)*delta_p)*norm(I0)/(1-pin)
    Y0=S0.extract(J,E);Y1=S0.extract(A,E)
    X=CA-kron(L0,dm(eye(14)))*CJ
    rhs=-flatten(Y1-L0*Y0)
    V=X.vstack(CR).hstack(rhs.vstack(zeros(16,1)))
    assert V.shape==(114,49)
    if replay is None:
        # Numeric pivoting merely proposes a rational interval certificate.
        arr=np.array(V.to_Matrix().tolist(),dtype=complex)
        pick=sorted(map(int,qr(arr.T,mode='economic',pivoting=True)[2][:49]))
        M0=V.extract(pick,list(range(49)))
        jac=np.linalg.inv(np.array(M0.to_Matrix().tolist(),dtype=complex))
        den=10**12
        nums=[[i,j,round(v.real*den),round(v.imag*den)] for i in range(49) for j,v in enumerate(jac[i,:])]
    else:
        assert replay['coefficient_spanning_columns']==cp
        pick=replay['augmented_minor_rows']; den=replay['augmented_preconditioner_den']
        nums=replay['augmented_preconditioner_numerators']
        assert len(set(pick))==49 and all(0<=j<114 for j in pick)
        M0=V.extract(pick,list(range(49)))
    ca=dm(s.SparseMatrix(49,49,{(i,j):(s.Rational(x,den)+s.I*s.Rational(y,den)) for i,j,x,y in nums}))
    defect=norm(dm(eye(49))-ca*M0)
    cn=norm(CJ)*dL
    bn=condnorm(weights,A,E)+dL*norm(Y0)+(norm(L0)+dL)*condnorm(weights,J,E)
    boxbound=defect+norm(ca)*(cn+bn)
    assert boxbound<1
    store=dict(chart_principal_indices=J,other_enlarged_indices=A,cross_column_indices=E,
          coefficient_spanning_columns=cp,augmented_minor_rows=pick,augmented_preconditioner_den=den,
          augmented_preconditioner_numerators=nums,
          row_encoding='first 98 rows are (remaining enlarged row, cross column) row-major; last 16 rows are spectator traces')
    out=dict(isotype=typ,chiral_variables_tested=('2,4','4,2')[k],
             complex_linear_relaxation=True,spectator_trace_equations=16,forbidden_blocks_zero=True,
             raw_coefficient_rank=len(cp),cross_equations=98,augmented_minor_size=49,
             principal_chart_inverse_times_variation=str(pin),
             augmented_center_inverse_defect=str(defect),augmented_uniform_Neumann_bound=str(boxbound),
             exact_left_null_formula='on selected 49 rows, lambda_i = (-1)^i det(C_pivot with row i removed); zero elsewhere',
             result='inconsistent at the pinned exact root even with complex chiral variables of unrestricted rank')
    return out,store


def main():
    p=argparse.ArgumentParser();p.add_argument('--out',required=True);p.add_argument('--matrix',required=True)
    p.add_argument('--certificate-in')
    a=p.parse_args()
    r,hr=read('p05_doublet_carrier_spin4_complement_extended16-20261202.json',
       '0d0df09b0d933543ee1efbde41e0c90a3a28646853c6871dd4307c942ed0ac29')
    seed,h=read('p05_doublet_carrier_spin4_complement_extended16_seed-20261202.json',r['rational_seed_sha256'])
    t,ht=read('p05_doublet_carrier_spin4_complement_joint_transfer-20261202.json',r['joint_transfer_receipt_sha256'])
    mat,hm=read('p05_doublet_carrier_spin4_complement_joint_transfer_matrix-20261202.json',t['witness_matrix_sha256'])
    t0,_=read('p05_doublet_carrier_spin4_complement_rank4-20261202.json')
    t1,h1=read('p05_doublet_carrier_spin4_complement_rank4_matrix-20261202.json',t0['witness_matrix_sha256'])
    sf,T,N,refs=bind()
    x,rad=refine(seed,r['algebraic_contraction'],quadratic_data(sf,T,N))
    H,hcoeff=center_high(T,N,x)
    lift_norm=norm(T*N)
    rU=lift_norm*rad
    variation=hcoeff*rU+8*rU*rU
    from pathlib import Path
    rb=json.loads(Path(a.certificate_in).read_bytes()) if a.certificate_in else None
    out=[];certificate=[]
    for k,typ in enumerate(('1,3','3,1')):
        tr1=mf(16,144,t1['blocks'][('2,4','4,2')[k]]['partial_trace_operator'])
        a1,b1=branch(typ,k,mat,t,tr1,H,variation,r['enlarged_columns_in_actual_tensor_charts'][k],rb['certificates'][k] if rb else None)
        out.append(a1);certificate.append(b1)
    text=json.dumps(dict(refined_center=[str(v) for v in x],root_radius=str(rad),certificates=certificate),
                    separators=(',',':'))+'\n'
    record=dict(schema='p05-six-fixed-extended16-root-nonscalar30-cross-no-v1',
        extended16_receipt_sha256=hr,source_seed_sha256=h,joint_transfer_receipt_sha256=ht,
        joint_transfer_matrix_sha256=hm,source_trace_matrix_sha256=h1,
        rational_contraction_iterations=3,refined_root_radius=str(rad),
        visible_lift_row_norm_bound=str(lift_norm),global_H33_entry_variation_bound=str(variation),results=out,certificate_matrix_sha256=sha256(text.encode()).hexdigest(),
        scope='fixed H33 from the extended16 certificate with invisible lift unchanged; no rank-four test needed; not a class exclusion')
    with open(a.out,'w') as f:json.dump(record,f,indent=2);f.write('\n')
    with open(a.matrix,'w') as f:f.write(text)


if __name__=='__main__':main()
