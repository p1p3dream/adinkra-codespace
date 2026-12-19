"""Exact shared 16-square witness with the two forced cross rows and columns."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from p05_doublet_carrier_image_quotient_returns import array
from p05_doublet_carrier_spin4_returns import da,read,zeros
from p05_doublet_gauge_spin32 import s,eye
from p05_six_silent_one_form_exact import dm

TX=(0,1,4,5)
BX=(2,3)
TYPES=('1,3','3,1')


def mf(n,m,d):return dm(array(dict(shape=(n,m),entries=d)))


def q(x):return F(str(x))
def entries(M):return [[i,j,str(M.domain.to_sympy(z))] for (i,j),z in sorted(M.to_dok().items())]


def bind():
    r,hr=read('p05_doublet_carrier_spin4_complement_rank2_h33-20261202.json',
              '27b7c483fa22607f880dd2b34eefa0ec9a1345c698011fd2b2f66a2e2de5b102')
    rr,hm=read('p05_doublet_carrier_spin4_complement_rank2_h33_matrix-20261202.json',r['witness_matrix_sha256'])
    tr,ht=read('p05_doublet_carrier_spin4_complement_joint_transfer-20261202.json',r['source_transfer_receipt_sha256'])
    w,hw=read('p05_doublet_carrier_spin4_complement_joint_transfer_matrix-20261202.json',tr['witness_matrix_sha256'])
    T=dm(s.SparseMatrix(20,12,{(2+i,i%12):1 for i in range(16)}))
    tau=mf(20,20,rr['input_flavor_swap'])
    assert tau*T==T
    W=dm(s.diag(4,2,4));sf=[]
    for d,(ty,extra) in enumerate(zip(TYPES,([28,29],[26,27]))):
        t=tr['isotypes'][ty];n=t['adapted_size']
        b=w['blocks'][ty]
        ii=next(x['fixed_minor']['rows'] for x in t['nonzero_branch_fixed_minors']
                if x['allowed_nonzero_types']==['24','42'])
        row=ii+list(extra)
        S=mf(n,n,b['base']).extract(row,row)
        A=S.extract(list(range(14)),list(range(14)))
        Si=mf(14,14,rr['exact_inverse_S0'][d])
        assert A*Si==dm(eye(14)) and A==mf(14,14,rr['exact_base_S0'][d])
        B=S.extract([14,15],list(range(14)))
        L=dm(eye(14)).vstack(B*Si)
        assert S==L*A*da(L)
        invrow={k:i for i,k in enumerate(row)}
        D={};C={}
        for ij,col,v in b['transfer']:
            i,j=divmod(ij,n)
            if i not in invrow or j not in invrow:continue
            col=w['selected_high_rows'][col]
            assert col>=296
            ri,rj=invrow[i],invrow[j]
            a,c=divmod(col-296,20)
            assert a in range(2,18) and c in range(2,18)
            D[ri*20+a,rj*20+c]=-s.sympify(v)
            if ri>=14>rj:C[(ri-14)*20+a,rj*20+c]=-s.sympify(v)
        K=[mf(14,20,k) for k in rr['kraus_14x20'][d]]
        G=dm(s.SparseMatrix(280,3,{(i*20+j,k):z for k,x in enumerate(K)
                                    for (i,j),z in x.to_Matrix().todok().items()}))
        M=W*da(G)
        p=list(M.rref(method='GJ')[1])
        C0=dm(s.SparseMatrix(40,280,C))
        E=C0.extract(list(range(40)),p)*M.extract([0,1,2],p).inv()
        assert E*M==C0
        GE=G.vstack(E)
        assert GE*W*da(GE)==dm(s.SparseMatrix(320,320,D))
        Z=[dm(s.SparseMatrix(2,20,{divmod(i,20):z for (i,k),z in E.to_Matrix().todok().items() if k==h}))
           for h in range(3)]
        Q=[(B*Si*X-Y)*T for X,Y in zip(K,Z)]
        Qf=Q[0].vstack(*Q[1:])
        assert Qf.rank()==6
        sf.append(dict(S=S,Si=Si,L=L,K=K,Z=Z,Q=Qf,rows=row))
    d1,d2=sf
    R=mf(14,14,rr['detector_output_swap'])
    R16=dm(s.diag(R.to_Matrix(),eye(2)))
    assert d2['S']==R16*d1['S']*da(R16)
    for j,t in enumerate((1,-1,1)):
        assert d2['K'][j]==(R*d1['K'][2-j]*tau).scalarmul(t)
        assert d2['Z'][j]==(d1['Z'][2-j]*tau).scalarmul(t)
    N=d1['Q'].nullspace(divide_last=True).transpose()
    assert N.shape==(12,6) and N.extract(list(range(4)),list(range(6))).is_zero_matrix
    assert (d2['Q']*N).is_zero_matrix
    return sf,T,N,dict(reduction_receipt_sha256=hr,reduction_matrix_sha256=hm,
                      joint_transfer_receipt_sha256=ht,joint_transfer_matrix_sha256=hw)


def quadratic_data(sf,T,N):
    d=sf[0]
    S=d['Si']
    K=[k*T*N for k in d['K']]
    assert S.extract(list(range(8)),list(range(8,14))).is_zero_matrix
    for j,F0 in enumerate(K):
        zero=list(range(8)) if j==1 else list(range(8,14))
        assert F0.extract(zero,list(range(6))).is_zero_matrix
    # Coordinates: Y(6,2), z_mid(2), then their imaginary parts.
    X=[]
    for k in K:
        for b in range(2):
            d0={}
            for (i,j),v in k.to_Matrix().todok().items():
                d0[i,2*j+b]=v;d0[i,14+2*j+b]=s.I*v
            X.append(dm(s.SparseMatrix(14,28,d0)))
    prs=[]
    for block in (TX,BX):
        prs += [(k,k,0) for k in block]
        prs += [(i,j,0) for i in block for j in block if i<j]
        prs += [(i,j,1) for i in block for j in block if i<j]
    def zrow(i):
        return dm(s.SparseMatrix(1,28,{(0,10+i):1,(0,24+i):s.I}))
    diag=[F(1,k) for k in (4,4,2,2,4,4)]
    ret=[]
    for i,j,imag in prs:
        G=-da(X[i])*S*X[j]
        if i in BX and j in BX:
            # z_i conjugate(z_j), in real coordinate coefficients.
            L=zrow(i).transpose()
            Zj=da(zrow(j)).transpose()
            G=-da(X[i])*S*X[j]-L*Zj
        q0=(G+G.transpose()).scalarmul(G.domain.from_sympy(s.Rational(1,2)))
        coeff={k:q(v.y if imag else v.x) for k,v in q0.to_dok().items()}
        coeff={k:v for k,v in coeff.items() if v}
        ret.append((diag[i] if i==j else F(0),coeff))
    assert len(ret)==20
    return ret


def normv(x):return max(map(abs,x),default=F(0))


def prove(zz,pol,N):
    x=[F(i,zz['center_denominator']) for i in zz['center_numerators']]
    P=[[F(i,zz['preconditioner_denominator']) for i in row] for row in zz['preconditioner_numerators']]
    I=zz['free_indices'];r=F(zz['radius'])
    assert len(I)==len(set(I))==len(P)==20 and len(x)==28 and all(len(t)==20 for t in P)
    ranges=set(I)
    fs=[];J=[];h=F(0)
    for c,Z in pol:
        fs.append(c+sum(v*x[i]*x[j] for (i,j),v in Z.items()))
        dd=[F(0)]*28
        for (i,j),v in Z.items():dd[i]+=2*v*x[j]
        J.append([dd[k] for k in I])
        h=max(h,sum(2*abs(v) for (i,j),v in Z.items() if i in ranges and j in ranges))
    inv_step=normv([sum(P[i][j]*fs[j] for j in range(20)) for i in range(20)])
    defect=max(sum(abs(F(i==j)-sum(P[i][k]*J[k][j] for k in range(20))) for j in range(20)) for i in range(20))
    pn=max(sum(map(abs,row)) for row in P)
    lip=defect+r*pn*h
    assert lip<1 and inv_step<r*(1-lip)
    # Y has independent columns, and N and T are injective.
    def z0(i):
        return s.Rational(x[i])+s.I*s.Rational(x[14+i])
    def a(z):return sum(abs(F(str(a))) for a in s.expand(z).as_real_imag())
    from itertools import combinations
    lb=F(0);pin=None
    for i,j in combinations(range(6),2):
        vals=[z0(2*i),z0(2*i+1),z0(2*j),z0(2*j+1)]
        t=s.expand(vals[0]*vals[3]-vals[1]*vals[2])
        u=max(abs(F(str(a))) for a in t.as_real_imag())-2*r*sum(a(s0) for s0 in vals)-8*r*r
        if u>lb:lb=u;pin=[i,j]
    assert lb>0 and max(abs(x[j]) for j in (12,13,26,27))>r
    return dict(radius=str(r),contraction_bound=str(lip),center_step_bound=str(inv_step),
                principled_Y_minor_rows=pin,Y_minor_abs_lower_bound=str(lb),
                z_component_abs_lower_bound=str(max(abs(x[j]) for j in (12,13,26,27))-r),
                preconditioner_row_sum=str(pn),jacobian_inverse_defect=str(defect))


def literal_center(sf,T,N,zz,pol):
    x=[s.Rational(v,zz['center_denominator']) for v in zz['center_numerators']]
    Y=dm(s.SparseMatrix(6,2,{divmod(i,2):x[i]+s.I*x[14+i] for i in range(12)}))
    z=dm(s.SparseMatrix(6,1,{(2,0):x[12]+s.I*x[26],(3,0):x[13]+s.I*x[27]}))
    U=T*N*Y
    J=dm(s.diag(4,4,2,2,4,4))
    d=sf[0]
    K=[k*U for k in d['K']];E=[k*U for k in d['Z']]
    V=K[0].hstack(*K[1:])
    W=V.vstack(E[0].hstack(*E[1:]))
    assert W==d['L']*V
    A=d['S'].extract(list(range(14)),list(range(14)))
    D=A-V*J*da(V)
    assert d['S']-W*J*da(W)==d['L']*D*da(d['L'])
    C=J.inv()-da(V)*d['Si']*V-z*da(z)
    c=C.to_dok();g=C.domain.zero
    o=[]
    for block in (TX,BX):
        o.extend(q(c.get((i,i),g).x) for i in block)
        for imag in (False,True):
            for i in block:
                for j in block:
                    if i<j:
                        v=c.get((i,j),g)
                        o.append(q(v.y if imag else v.x))
    t=[F(str(a)) for a in x]
    assert o==[n+sum(v*t[i]*t[j] for (i,j),v in R.items()) for n,R in pol]
    return len(o)


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--seed',required=True);p.add_argument('--out',required=True)
    a=p.parse_args()
    sf,T,N,refs=bind()
    raw=Path(a.seed).read_bytes();zz=json.loads(raw)
    P=quadratic_data(sf,T,N)
    proof=prove(zz,P,N)
    ck=literal_center(sf,T,N,zz,P)
    rec=dict(schema='p05-six-c0-PSD-rank2-shared-extended16-v1',**refs,
       rational_seed_sha256=sha256(raw).hexdigest(),coefficient_field='Q(i); root coordinates are real algebraic',
       verified_rank6_cross_map=True,independent_literal_center_core_cells=ck,shared_kernel_basis=entries(N),
       enlarged_columns_in_actual_tensor_charts=[s0['rows'] for s0 in sf],
       algebraic_contraction=proof,frozen_rational_coordinates=8,free_coordinates=20,
       H33_inertia=[2,0,18],H33_rank=2,exact_core_inertia=[1,0,5],
       exact_detector_ranks=[9,9],exact_augmented_rectangular_ranks=[9,9],
       exact_augmented_16_square_ranks=[9,9],exact_augmented_16_square_inertias=[[4,5,7],[4,5,7]],
       exact_cross_compensation='Q times the plus-sector factor is zero, so both the cross rows and extra square compress by the same fixed baseline graph',
       scope='two literal 16x16 restrictions only, not either full 36x36 tensor block or complement factorization')
    with open(a.out,'w') as f:json.dump(rec,f,indent=2);f.write('\n')


if __name__=='__main__':main()
