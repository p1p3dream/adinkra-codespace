"""Exact real-linear joint obstruction with all four invisible rows of the PSD lift free."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import qr

from p05_doublet_carrier_spin4_complement_extended16 import bind,quadratic_data
from p05_doublet_carrier_spin4_complement_gram import kron
from p05_doublet_carrier_spin4_complement_rank4 import flatten
from p05_doublet_carrier_spin4_complement_nonscalar30 import CHART,abs1,condnorm,mf,norm,refine
from p05_doublet_carrier_spin4_returns import da,read,zeros
from p05_doublet_gauge_spin32 import s,eye
from p05_six_silent_one_form_exact import dm
from sympy.polys.matrices import DomainMatrix

INVIS={0,1,18,19}
BRANCH_ROWS=[[18,19],[0,1]]


def U_center(T,N,x):
    Y=dm(s.SparseMatrix(6,2,{divmod(i,2):s.Rational(x[i])+s.I*s.Rational(x[14+i]) for i in range(12)}))
    U=T*N*Y
    assert U.extract(sorted(INVIS),[0,1]).is_zero_matrix
    return U


def realify(A):
    R={};I={}
    d=A.domain
    for (i,j),v in A.to_dok().items():
        if v.x:R[i,j]=d(v.x,0)
        if v.y:I[i,j]=d(v.y,0)
    return DomainMatrix.from_dok(R,A.shape,d).vstack(DomainMatrix.from_dok(I,A.shape,d))


def hermitian_chart():
    out={};k=0
    for i in range(12):out[12*i+i,k]=1;k+=1
    for i in range(12):
        for j in range(i+1,12):
            out[12*i+j,k]=out[12*j+i,k]=1;k+=1
            out[12*i+j,k]=s.I;out[12*j+i,k]=-s.I;k+=1
    assert k==144
    return dm(s.SparseMatrix(144,144,out))


def run_one(typ,k,r,transfer,trace,U,rU,rows,c0=None):
    n=30;sn=14
    J=CHART[typ];A=[i for i in rows if i not in J];E=sorted(set(range(n))-set(rows))
    assert len(A)==7 and len(E)==14
    R=J+A;ri={i:t for t,i in enumerate(R)};ei={i:t for t,i in enumerate(E)}
    b=transfer['blocks'][typ]
    S0=mf(n,n,b['base'])
    field=S0.domain; z0=field.zero; ii=field.from_sympy(s.I)
    uv=U.to_dok();H=(U*da(U)).to_dok()
    hvar=8*rU*max(abs1(v) for v in uv.values())+8*rU*rU
    cst={};coef={};gv={};dw={};ew={};tv=set();cross_terms=0
    varset=BRANCH_ROWS[k]

    def add(d,i,x):
        v=d.get(i,z0)+x
        if v:d[i]=v
        elif i in d:del d[i]

    for ij,c,v in b['transfer']:
        i,j=divmod(ij,n);h=transfer['selected_high_rows'][c];z=field.from_sympy(s.sympify(v))
        cij=i in ri and j in ei
        bij=i in ri and j in ri
        if h<288:
            assert not bij
            if cij:
                assert h//144==k
                coef[sn*ri[i]+ei[j],h%144]=z
        if h<296:continue
        a,b=divmod(h-296,20)
        u=H.get((a,b),z0)
        if u:add(cst,(i,j),z*u)
        if bij:
            assert a not in INVIS and b not in INVIS
            dw[i,j]=dw.get((i,j),F(0))+abs1(z)*hvar
        if cij:
            assert (a in INVIS)!=(b in INVIS)
            cross_terms+=1
            vrow=a if a in INVIS else b
            tvr=b if a in INVIS else a
            tv.add(vrow)
            assert vrow in varset
            o=sn*ri[i]+ei[j]
            ew[o]=ew.get(o,F(0))+8*rU*abs1(z)
            for j0 in (0,1):
                v0=uv.get((tvr,j0),z0)
                c1=2*varset.index(vrow)+j0
                if a in INVIS:
                    v0=field(v0.x,-v0.y);j1=ii
                else:j1=-ii
                add(gv,(o,c1),z*v0)
                add(gv,(o,c1+4),z*j1*v0)
    assert cross_terms==288 and tv==set(varset)
    B=S0+DomainMatrix.from_dok(cst,S0.shape,field)
    raw=DomainMatrix.from_dok(coef,(224,144),field)*hermitian_chart()
    trc=trace*hermitian_chart()
    cp=list(realify(raw.vstack(trc)).rref(method='GJ')[1])
    assert len(cp)==80
    Jflat=list(range(126));Aflat=list(range(126,224))
    CJ=raw.extract(Jflat,cp);CA=raw.extract(Aflat,cp)
    gg=DomainMatrix.from_dok(gv,(224,8),field)
    GJ=gg.extract(Jflat,list(range(8)));GA=gg.extract(Aflat,list(range(8)))
    P0=B.extract(J,J);L0=B.extract(A,J)*P0.inv()
    dP=condnorm(dw,J,J)
    pin=norm(P0.inv())*dP
    assert pin<1
    dL=(condnorm(dw,A,J)+norm(L0)*dP)*norm(P0.inv())/(1-pin)
    C=CA-kron(L0,dm(eye(sn)))*CJ
    G=GA-kron(L0,dm(eye(sn)))*GJ
    # Y_J,Y_A are constant: every active cross transfer term is linear in V,
    # all with exactly one invisible row, so none survive at V=0.
    YJ=B.extract(J,E);YA=B.extract(A,E)
    assert YJ==S0.extract(J,E) and YA==S0.extract(A,E)
    y=-flatten(YA-L0*YJ)
    M=realify(C.hstack(G,y).vstack(trc.extract(list(range(16)),cp).hstack(zeros(16,9))))
    assert M.shape==(228,89)
    if c0 is None:
        arr=np.array(M.to_Matrix().tolist(),dtype=float)
        ix=sorted(map(int,qr(arr.T,mode='economic',pivoting=True)[2][:89]))
        iv=np.linalg.inv(arr[ix,:]);den=10**11
        ints=[[i,j,round(float(x)*den)] for i,r0 in enumerate(iv) for j,x in enumerate(r0)]
    else:
        assert c0['chiral_spanning_real_columns']==cp
        ix=c0['augmented_rows'];den=c0['preconditioner_denominator'];ints=c0['preconditioner_numerators']
        assert len(set(ix))==89 and all(0<=i<228 for i in ix)
    C0=dm(s.SparseMatrix(89,89,{(i,j):s.Rational(x,den) for i,j,x in ints if x}))
    defect=norm(dm(eye(89))-C0*M.extract(ix,list(range(89))))
    dGj=max((ew.get(i,F(0)) for i in Jflat),default=F(0))
    dGa=max((ew.get(i,F(0)) for i in Aflat),default=F(0))
    dC=dL*norm(CJ)
    dG=dGa+dL*norm(GJ)+(norm(L0)+dL)*dGj
    db=dL*norm(YJ)
    cert=defect+norm(C0)*(dC+dG+db)
    assert cert<1
    data=dict(chiral_spanning_real_columns=cp,augmented_rows=ix,preconditioner_denominator=den,
              preconditioner_numerators=ints,principal_chart=J,other_enlarged_rows=A,remaining_cross_columns=E,
              invisible_variable_rows=varset)
    res=dict(isotype=typ,invisible_factor_rows=varset,visible_to_invisible_cross_terms=cross_terms,
        augmented_minor_size=89,raw_chiral_rank=80,invisible_real_variables=8,
        principal_inverse_times_variation=str(pin),augmented_center_defect=str(defect),
        augmented_uniform_Neumann_bound=str(cert),
        exact_left_null='cofactors of the first 88 columns of the selected 89 rows, zero elsewhere',
        result='inconsistent with arbitrary invisible rows and unrestricted Hermitian chiral ranks')
    return res,data


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--out',required=True);p.add_argument('--matrix',required=True)
    p.add_argument('--certificate-in')
    a=p.parse_args()
    root,hr=read('p05_doublet_carrier_spin4_complement_extended16-20261202.json',
        '0d0df09b0d933543ee1efbde41e0c90a3a28646853c6871dd4307c942ed0ac29')
    seed,hs=read('p05_doublet_carrier_spin4_complement_extended16_seed-20261202.json',root['rational_seed_sha256'])
    r,ht=read('p05_doublet_carrier_spin4_complement_joint_transfer-20261202.json',root['joint_transfer_receipt_sha256'])
    mat,hm=read('p05_doublet_carrier_spin4_complement_joint_transfer_matrix-20261202.json',r['witness_matrix_sha256'])
    tr0,_=read('p05_doublet_carrier_spin4_complement_rank4-20261202.json')
    tr,htr=read('p05_doublet_carrier_spin4_complement_rank4_matrix-20261202.json',tr0['witness_matrix_sha256'])
    sf,T,N,_=bind()
    x,rad=refine(seed,root['algebraic_contraction'],quadratic_data(sf,T,N),steps=4)
    U=U_center(T,N,x)
    rU=rad*norm(T*N)
    projected=[];detail=[]
    supplied=json.loads(Path(a.certificate_in).read_bytes()) if a.certificate_in else None
    for k,t in enumerate(('1,3','3,1')):
        trace=mf(16,144,tr['blocks'][('2,4','4,2')[k]]['partial_trace_operator'])
        y,z=run_one(t,k,r,mat,trace,U,rU,root['enlarged_columns_in_actual_tensor_charts'][k],
                     supplied['certificates'][k] if supplied is not None else None)
        projected.append(y);detail.append(z)
    enc=json.dumps(dict(refined_center=[str(v) for v in x],radius=str(rad),certificates=detail),
                   separators=(',',':'))+'\n'
    out=dict(schema='p05-six-fixed-visible-root-arbitrary-invisible-rows-no-v1',
        visible_root_receipt_sha256=hr,source_seed_sha256=hs,transfer_receipt_sha256=ht,
        transfer_matrix_sha256=hm,trace_matrix_sha256=htr,
        contraction_iterations=4,refined_root_radius=str(rad),visible_factor_radius_bound=str(rU),
        shared_invisible_rows=sorted(INVIS),invisible_real_parameter_count=16,
        no_invisible_swap_parity=True,rank_caps_relaxed=True,
        joint_equation_structure='block diagonal on the two disjoint invisible row pairs and two chiral matrices; the pairs are parts of one common V',
        results=projected,certificate_matrix_sha256=sha256(enc.encode()).hexdigest(),
        scope='no lift of this fixed visible PSD root to both rank-nine nonscalar tensor systems; no claim for a new visible root')
    with open(a.matrix,'w') as f:f.write(enc)
    with open(a.out,'w') as f:json.dump(out,f,indent=2);f.write('\n')


if __name__=='__main__':main()
