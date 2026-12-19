"""Exact coupled positive-plane atlas, rank strata, and scoped polynomial exclusion."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import qr

from p05_doublet_carrier_spin4_complement_extended16 import bind,quadratic_data,mf,entries
from p05_doublet_carrier_spin4_complement_graph_family import kron
from p05_doublet_carrier_spin4_complement_invisible_lift import realify
from p05_doublet_carrier_spin4_complement_nonscalar30 import norm,refine
from p05_doublet_carrier_spin4_returns import da,read
from p05_doublet_gauge_spin32 import s,eye
from p05_six_silent_one_form_exact import dm
from sympy.polys.matrices import DomainMatrix


def kmap(P):
    # Rows are the real and imaginary parts of K=V P† in row-major
    # coefficient order. Columns are the 8 real entries of the 2x2 V.
    D=P.domain;out={}
    for (j,k),z in P.to_dok().items():
        for i in range(2):
            row=6*i+j;col=2*i+k
            for (a,b),v in [((row,col),z.x),((row,col+4),z.y),
                             ((row+12,col),-z.y),((row+12,col+4),z.x)]:
                if v:out[a,b]=D(v,0)
    return DomainMatrix.from_dok(out,(24,8),D)


def adj2(A):
    g=A.to_dok();z=A.domain.zero
    vals={(0,0):g.get((1,1),z),(0,1):-g.get((0,1),z),
          (1,0):-g.get((1,0),z),(1,1):g.get((0,0),z)}
    return DomainMatrix.from_dok({k:v for k,v in vals.items() if v},(2,2),A.domain)


def branch_data(b,g):
    indices=b['null_free_variable_indices']
    ci=[i for i,j in enumerate(indices) if j<144]
    ki=[i for i,j in enumerate(indices) if j>=144]
    assert len(ci)==96 and [indices[j] for j in ki]==list(range(144,168))
    F0=mf(196,120,b['top_rectangle_full_map'])
    dt=F0.extract(list(range(196)),ci)
    piv=list(realify(dt).rref(method='GJ')[1]);assert len(piv)==32
    Fch=dt.extract(list(range(196)),piv)
    FK=F0.extract(list(range(196)),ki)
    Z0=mf(196,1,b['top_rectangle_base'])
    R=[mf(6,14,E) for E in b['remaining_radical_coefficients_6_by_14_per_channel']]
    H={k:mf(6,6,v) for k,v in g.items()}
    # Real variables in this reduced image have actual preimages with
    # invisible K unchanged; chiral ranks remain a separate test.
    return Fch,FK,Z0,R,H,[ci[j] for j in piv],ki


def form(P,d,include_middle):
    Fch,FK,Z0,R,H,_,_=d
    L0=da(P)*R[0];L2=da(P)*R[2]
    L=L0.vstack(L2)
    B=da(P)*(H['00'].scalarmul(2)-H['11'])*P
    if include_middle:L=L.vstack(adj2(B)*da(P)*R[1])
    S=Fch.hstack(FK*kmap(P),Z0)
    C=realify(kron(L,dm(eye(14)))*S)
    assert C.shape==((168 if include_middle else 112),41)
    return C,L,S,B


def eliminate_at_plane(P,d):
    # This works on any exact plane, including all singular coefficient strata.
    M,_,_,B=form(P,d,True)
    rows=list(range(M.shape[0]));C=M.extract(rows,list(range(40)));b=-M.extract(rows,[40])
    G,piv=C.hstack(b).rref(method='GJ')
    r=len(C.rref(method='GJ')[1])
    if 40 in piv:
        assert len(piv)==r+1
        return dict(consistent=False,coefficient_rank=r,augmented_rank=r+1)
    assert len(piv)==r
    rank=r; free=sorted(set(range(40))-set(piv)); vals=G.to_dok(); D=C.domain
    x=DomainMatrix.from_dok({(i,0):vals[j,40] for j,i in enumerate(piv) if (j,40) in vals},(40,1),D)
    coef={(i,j):D.one for j,i in enumerate(free)}
    for j,i in enumerate(piv):
        for k,u in enumerate(free):
            if (j,u) in vals:coef[i,k]=-vals[j,u]
    N=DomainMatrix.from_dok(coef,(40,len(free)),D)
    assert C*x==b and (C*N).is_zero_matrix
    return dict(consistent=True,coefficient_rank=r,augmented_rank=r,
                particular=entries(x),kernel=entries(N),free=free)


def choose_minor(M,old=None):
    if old is None:
        arr=np.array(M.to_Matrix().tolist(),dtype=float)
        rows=sorted(map(int,qr(arr.T,mode='economic',pivoting=True)[2][:41]))
        a=np.linalg.inv(arr[rows,:]);den=10**12
        num=[[round(float(y)*den) for y in l] for l in a]
    else:
        rows=old['rows'];den=old['preconditioner_denominator'];num=old['preconditioner_numerators']
        assert len(set(rows))==41 and all(0<=i<M.shape[0] for i in rows)
    R=dm(s.Matrix(41,41,[s.Rational(n,den) for ln in num for n in ln]))
    return rows,R,den,num


def witness_exclusion(Di,Y,r0,d,I,replay=None):
    selector=Di.extract(I,list(range(6)))
    S=selector*Y;Si=S.inv()
    chart_pin=norm(Si)*norm(selector)*(4*r0)
    assert chart_pin<1
    P=Y*Si
    assert (Di*P).extract(I,[0,1])==dm(eye(2))
    dP=(4*r0+norm(P)*norm(selector)*4*r0)*norm(Si)/(1-chart_pin)
    M,L,Z,B=form(P,d,False)
    Rs=d[3];bL=6*dP*max(norm(Rs[j]) for j in (0,2))
    bZ=2*dP*norm(d[1])
    delta=bL*norm(Z)+(norm(L)+bL)*bZ
    rr,C,den,num=choose_minor(M,replay)
    E=M.extract(rr,list(range(41)))
    bound=norm(dm(eye(41))-C*E)+norm(C)*delta
    assert bound<1
    return dict(chart_pivots=I,rows=rr,preconditioner_denominator=den,preconditioner_numerators=num,
                chart_inverse_times_variation=str(chart_pin),minor_uniform_Neumann_bound=str(bound),
                polynomial='determinant of selected rows of the 112x41 augmented OUTER system in this chart',
                chart_solution_restriction='this polynomial must vanish; its nonzero locus is excluded regardless of the middle condition')


def generator(d,idx):
    P0=d[4]
    return dict(isotype=idx,Z0=entries(d[2]),chiral_map_196x32=entries(d[0]),
                invisible_map_196x24=entries(d[1]),
                R0_R1_R2=[entries(x) for x in d[3]],
                G00_G22_G02_G11={k:entries(v) for k,v in P0.items()},
                chiral_original_free_indices=d[5],invisible_original_free_indices=d[6])


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--out',required=True);p.add_argument('--matrix',required=True)
    p.add_argument('--certificate-in')
    p.add_argument('--evaluate-plane',help='exact rational 6x2 P in sparse triples; optional conditional elimination')
    a=p.parse_args()
    c,hc=read('six-positive-plane-charts-20261202.json',
              'bfc93859e05a4b046b71ff62d858ad98c7d7d1476a2e646d75b4259d8d4c7730')
    r,hr=read('p05_doublet_carrier_spin4_complement_graph_family-20261202.json',
             '627af12e90ff11e460d9f617e58a6ac871b4861a22507a5b9fe24dcba4cac3da')
    w,hw=read('p05_doublet_carrier_spin4_complement_graph_family_matrix-20261202.json',r['certificate_matrix_sha256'])
    o,ho=read('p05_doublet_carrier_spin4_complement_outer_plane-20261202.json',c['outer_receipt_sha256'])
    m,hm=read('p05_doublet_carrier_spin4_complement_outer_plane_matrix-20261202.json',o['witness_matrix_sha256'])
    assert hm==c['source_matrix_sha256']
    ds=[branch_data(v,g) for v,g in zip(w['blocks'],m['core_plane_coefficient_matrices'])]
    g,hg=ds[0][4],ds[1][4]
    assert hg['00']==g['22'] and hg['22']==g['00'] and hg['11']==g['11'] and hg['02']==da(g['02'])
    D=mf(6,6,c['basis']);Di=D.inv()
    A=mf(6,6,c['diagonal']);assert da(D)*ds[0][4]['00']*D==A
    cc=A.to_dok();assert all(cc[i,i].x>0 for i in range(3)) and cc[3,3].x<0
    assert Di.extract([0,1,2],list(range(6)))==mf(3,6,c['chart_covectors'])
    root,h=read('p05_doublet_carrier_spin4_complement_extended16-20261202.json')
    s0,hs=read('p05_doublet_carrier_spin4_complement_extended16_seed-20261202.json',root['rational_seed_sha256'])
    sf,T,N,_=bind()
    x,r0=refine(s0,root['algebraic_contraction'],quadratic_data(sf,T,N),steps=4)
    Y=dm(s.SparseMatrix(6,2,{divmod(i,2):s.Rational(x[i])+s.I*s.Rational(x[14+i]) for i in range(12)}))
    old=json.loads(Path(a.certificate_in).read_bytes()) if a.certificate_in else None
    certs=[]
    point=None
    if a.evaluate_plane:
        P=mf(6,2,json.loads(Path(a.evaluate_plane).read_bytes()))
        point=[eliminate_at_plane(P,d) for d in ds]
    for k,I in enumerate(c['chart_row_pairs']):
        certs.append(witness_exclusion(Di,Y,r0,ds[0],I,old['charts'][k] if old else None))
    text=json.dumps(dict(basis_D=entries(D),charts=certs,
        block_data=[generator(d,k) for d,k in zip(ds,('1,3','3,1'))],
        variable_order='Ptilde with identity on the two chart rows and eight free complex coordinates elsewhere; P=D Ptilde',
        rank_stratum_polynomials=dict(g='g_j=e_j(C^T C)',h='h_j=e_j([C|b]^T[C|b])',
                         use='for each side independently and r=0..40: g_r>0, g_(r+1)=0, h_(r+1)=0, g_0=1, g_41=0')),
         separators=(',',':'))+'\n'
    result=dict(schema='p05-six-three-chart-coupled-plane-reduction-v1',
        positive_chart_receipt_sha256=hc,graph_receipt_sha256=hr,graph_matrix_sha256=hw,
        reference_core_root_receipt_sha256=h,reference_core_root_seed_sha256=hs,
        charts=c['chart_row_pairs'],per_chart_free_real_plane_coordinates=16,
        core_plane_equalities='P^dagger (G00-G22)P=0, P^dagger G02 P=0, det(B)=0, B=P^dagger(2G00-G11)P',
        core_positive_tests='P^dagger G00 P positive definite; trace(B)>0',
        full_affine_cross_operator='apply [P^dagger R0; P^dagger R2; adj(B) P^dagger R1] to Z0 + Fch*u + FK*real_vec(V P^dagger) on each side',
        per_side_effective_chiral_real_variables=32,per_side_physical_invisible_real_variables=8,
        per_side_linear_coefficient_shape=[168,40],
        singular_rank_branches_included=list(range(41)),
        excluded_polynomial_locus='one certified nonzero augmented outer determinant per chart; any solution is in its zero locus',
        known_core_root_chart_checks=[{k:v for k,v in d.items() if k!='preconditioner_numerators'} for d in certs],
        certificate_matrix_sha256=sha256(text.encode()).hexdigest(),
        full_chart_feasibility_decided=False,
        scope='scoped exact algebraic exclusion; proper minor zero loci (including singular strata) remain open. No new root, bottom fit or roster-wide exclusion.')
    if point is not None:result['evaluated_plane_linear_strata']=point
    with open(a.matrix,'w') as f:f.write(text)
    with open(a.out,'w') as f:json.dump(result,f,indent=2);f.write('\n')


if __name__=='__main__':main()
