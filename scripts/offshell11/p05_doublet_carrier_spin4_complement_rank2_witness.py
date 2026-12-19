"""Rational contraction certificate for an exact shared rank-two H33 witness."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json

from p05_doublet_carrier_image_quotient_returns import array
from p05_doublet_carrier_spin4_returns import da,read
from p05_doublet_gauge_spin32 import s
from p05_six_silent_one_form_exact import dm


def fm(rows,cols,entries):
    return dm(array(dict(shape=(rows,cols),entries=entries)))


def q(z):
    assert not z.y
    return F(str(z.x))


def normv(x):return max(map(abs,x),default=F(0))
def normm(x):return max((sum(abs(a) for a in t) for t in x),default=F(0))


def degrees(r):
    dr=dm(s.diag(*([s.I,s.I,1,1]*3+[1,1])))
    T=dm(s.SparseMatrix(20,12,{(2+i,i%12):[s.I,s.I,1,1][i%4] for i in range(16)}))
    # T places the same first flavor vector in A and D and is literal tau-even.
    tau=fm(20,20,r['input_flavor_swap'])
    assert tau*T==T
    B0=fm(14,14,r['exact_inverse_S0'][0])
    B=da(dr)*B0*dr
    assert B==da(B)
    K=[da(dr)*fm(14,20,e)*T for e in r['kraus_14x20'][0]]
    assert all(not z.y for b in [B,*K] for z in b.to_dok().values())
    E=[]
    for k in K:
        for j in range(2):
            E.append(dm(s.SparseMatrix(14,30,{(r,2*c+j):k.domain.to_sympy(v) for (r,c),v in k.to_dok().items()})))
    cst=[F(1,4),F(-1,4),F(1,2),F(-1,2),F(1,4),F(-1,4)]
    pol=[]
    for i in range(6):
        for j in range(i,6):
            Q=da(E[i])*B*E[j]
            Q=-(Q+Q.transpose()).scalarmul(Q.domain.from_sympy(s.Rational(1,2)))
            ds={k:q(v) for k,v in Q.to_dok().items()}
            ds[24+i,24+j]=ds.get((24+i,24+j),F(0))-F(1,2)
            ds[24+j,24+i]=ds.get((24+j,24+i),F(0))-F(1,2)
            pol.append((cst[i] if i==j else F(0),ds))
    return pol


def prove(z,pol):
    x=[F(i,z['center_denominator']) for i in z['center_numerators']]
    A=[[F(i,z['preconditioner_denominator']) for i in row] for row in z['preconditioner_numerators']]
    free=z['free_indices'];rs=F(z['radius'])
    assert len(x)==30 and len(set(free))==len(free)==len(A)==21 and all(len(t)==21 for t in A)
    assert all(0<=i<30 for i in free) and rs>0
    fi=set(free)
    F0=[];J=[];hmax=F(0)
    for c,d in pol:
        F0.append(c+sum(v*x[i]*x[j] for (i,j),v in d.items()))
        gg=[F(0)]*30
        for (i,j),v in d.items():gg[i]+=2*v*x[j]
        J.append([gg[i] for i in free])
        hmax=max(hmax,sum(2*abs(v) for (i,j),v in d.items() if i in fi and j in fi))
    center_defect=normm([[F(i==j)-sum(A[i][k]*J[k][j] for k in range(21)) for j in range(21)] for i in range(21)])
    displacement=normv([sum(A[i][j]*F0[j] for j in range(21)) for i in range(21)])
    dn=normm(A)
    lipschitz=center_defect+rs*dn*hmax
    assert lipschitz<1 and displacement<(1-lipschitz)*rs
    # The first two rows give one certified 2x2 minor of U.
    det=x[0]*x[3]-x[1]*x[2]
    err=rs*sum(abs(v) for v in x[:4])+2*rs*rs
    assert abs(det)>err
    assert abs(x[29])>rs
    return dict(radius=str(rs),center_inverse_defect=str(center_defect),hessian_row_sum_bound=str(hmax),
        preconditioner_row_sum_norm=str(dn),uniform_contraction_bound=str(lipschitz),
        center_step_bound=str(displacement),map_to_interior_margin=str(rs*(1-lipschitz)-displacement),
        U_pinned_minor_abs_lower_bound=str(abs(det)-err),v_component_abs_lower_bound=str(abs(x[29])-rs),
        free_coordinate_count=21,frozen_rational_coordinate_count=9)


def main():
    p=argparse.ArgumentParser();p.add_argument('--seed',required=True);p.add_argument('--out',required=True)
    a=p.parse_args()
    prep,h=read('p05_doublet_carrier_spin4_complement_rank2_h33-20261202.json',
                '27b7c483fa22607f880dd2b34eefa0ec9a1345c698011fd2b2f66a2e2de5b102')
    exact,hh=read('p05_doublet_carrier_spin4_complement_rank2_h33_matrix-20261202.json',prep['witness_matrix_sha256'])
    assert prep['choi_psd_weights']==[['4','2','4'],['4','2','4']]
    under=next(x for x in prep['signature_screen'] if x['H33_inertia']==[1,1])
    compatible=next(x for x in under['compatible_core_sign_pairs'] if x['core1']==x['core2']==[1,0])
    b=open(a.seed,'rb').read();z=json.loads(b)
    proof=prove(z,degrees(exact))
    result=dict(schema='p05-six-c0-exact-algebraic-shared-rank2-witness-v1',
        source_reduction_receipt_sha256=h,source_reduction_matrix_sha256=hh,
        rational_seed_sha256=sha256(b).hexdigest(),certified_contraction=proof,
        witness='unique zero of the explicit 21 rational polynomials in the archived box, with nine remaining coordinates fixed',
        H33_inertia=[1,1,18],H33_exact_rank=2,
        exact_shared_tensor_detector_ranks=[9,9],detector_inertias=[[7,2,5],[7,2,5]],
        both_core_inertias=[[1,0,5],[1,0,5]],tau_even=True,
        compatible_c0_complement_allocation=compatible['example_complement'],
        scope='one shared exact algebraic H33 for the two fixed c=0 tensor detectors only, not a full tensor block or complement realization')
    with open(a.out,'w') as f:json.dump(result,f,indent=2);f.write('\n')


if __name__=='__main__':main()
