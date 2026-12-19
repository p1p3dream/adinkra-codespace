"""Exact exclusion of deficient physical invisible factors via paired cancellations."""
import argparse
from functools import reduce
from hashlib import sha256
from itertools import combinations
import json

from p05_doublet_carrier_spin4_complement_extended16 import bind,mf,entries
from p05_doublet_carrier_spin4_complement_rank4 import obj_m
from p05_doublet_carrier_spin4_returns import da,read,zeros
from p05_doublet_gauge_spin32 import s
from p05_six_silent_one_form_exact import dm

HC=[1,3,6]
HH=[0,3,4,7]
IC=[0,2,4,5]
II=[1,2,5,6]


def slot(M,j,top=True):
    return M.extract(list(range(j,56 if top else 98,7)),list(range(M.shape[1])))


def half(M,j):
    return M.extract(list(range(56+j,98,7)),list(range(M.shape[1])))


def partition(A,V,B):
    for j in range(7):
        a,v,b=[slot(M,j) for M in (A,V,B)]
        if j in HC:
            assert v.is_zero_matrix and b.is_zero_matrix
            assert a.extract(list(range(8)),II).is_zero_matrix and a.rank()==4
        else:
            assert a.extract(list(range(8)),HH).is_zero_matrix
        a,v,b=[half(M,j) for M in (A,V,B)]
        if j in (0,2,4,5):
            assert v.is_zero_matrix and b.is_zero_matrix
            assert a.extract(list(range(6)),II).is_zero_matrix
        else:assert a.extract(list(range(6)),HH).is_zero_matrix


def bezout(pol):
    # Explicit polynomial combination yielding 1, over Q(i).
    g=None;co={}
    for k,p in enumerate(pol):
        if p.is_zero:continue
        if g is None:
            g=p.monic();co[k]=s.Poly(1/p.LC(),p.gen,extension=s.I)
        else:
            a,b,h=s.gcdex(g,p)
            co={j:a*v for j,v in co.items() if not (a*v).is_zero}
            if not b.is_zero:co[k]=b
            g=h
        if g.degree()==0:
            assert sum((v*pol[j] for j,v in co.items()),s.Poly(0,p.gen,extension=s.I)).as_expr()==1
            return [[j,[[k0,str(s.expand(c))] for (k0,),c in a.terms()]] for j,a in sorted(co.items())]
    raise AssertionError('rank-drop locus not empty')


def rank_one_check(M0,M1,G):
    pairs=list(combinations(range(6),2))
    d=M0.domain
    mats=[M0+M1.scalarmul(t) for t in range(5)]
    vand=dm(s.Matrix([[a**b for b in range(5)] for a in range(5)]))
    V=vand.inv();cof={}
    for i,j in pairs:
        keep=[k for k in range(6) if k not in (i,j)]
        h=[m.extract(keep,list(range(4))).det() for m in mats]
        p=V*obj_m(5,1,{(i,0):v for i,v in enumerate(h) if v},d)
        cof[i,j]=p.to_dok()
    x=s.symbols('t')
    pol=[s.Poly(sum(d.to_sympy(z)*x**i for (i,_),z in v.items()),x,extension=s.I) for v in cof.values()]
    g=reduce(lambda a,b:a.gcd(b),pol)
    assert g.as_expr()==1
    bc=bezout(pol)
    assert M1.rank()==4
    P=[]
    for k0 in range(5):
        w={}
        for (i,j),v in cof.items():
            q=v.get((k0,0))
            if q:
                q=d(q.x,-q.y)*((-1)**(i+j-1))
                w[i,j]=q;w[j,i]=-q
        P.append(obj_m(6,6,w,d))
    assert (da(M0)*P[0]).is_zero_matrix and (da(M1)*P[4]).is_zero_matrix
    for j in range(1,5):assert (da(M0)*P[j]+da(M1)*P[j-1]).is_zero_matrix
    data={}
    for tf,U in enumerate(G):
        for a in range(5):
            for b0 in range(5):
                Z=da(P[a])*U*P[b0]
                for (i,j),v in Z.to_dok().items():data[(tf*36+i*6+j,5*a+b0)]=v
    C=obj_m(108,25,data,d)
    rows=list(C.transpose().rref(method='GJ')[1])
    assert len(rows)==25
    Q=C.extract(rows,list(range(25)))
    Qinv=Q.inv()
    e0=Qinv.extract([0],list(range(25)))
    e4=Qinv.extract([24],list(range(25)))
    assert e0*Q==dm(s.SparseMatrix(1,25,{(0,0):1}))
    assert e4*Q==dm(s.SparseMatrix(1,25,{(0,24):1}))
    cert=dict(complement_pairs=pairs,M_of_w0=entries(M0),M_of_w1=entries(M1),
        complementary_minors_coefficients=[[list(k),[[i,str(d.to_sympy(y))] for (i,_),y in sorted(v.items())]]
                                           for k,v in cof.items()],
        bezout_identity_for_finite_maximal_minors=bc,
        homogeneous_kernel_plane_coefficients=[entries(a) for a in P],
        plane_residual_coefficient_size=list(C.shape),selected_residual_polynomials=rows,
        selected_residual_coefficient_matrix=entries(Q),
        constant_coefficient_isolation=entries(e0),infinity_coefficient_isolation=entries(e4),
        residual_row_order='G00-G22, G02, G02†; each 6x6 row-major; column order t^a conjugate(t)^b lexicographic')
    stats=dict(projective_pencil_rank=4,finite_minor_gcd='1',infinity_rank=4,
               residual_monomial_rank=25,both_projective_w_patches_excluded=True)
    return stats,cert


def main():
    p=argparse.ArgumentParser();p.add_argument('--out',required=True);p.add_argument('--matrix',required=True)
    a=p.parse_args()
    z,h=read('six-atlas-paired-columns-20261202.json',
             'f6a9af85438a1a2cb3d2fcaec291b085842cf291903dc6f0311d7832d1315831')
    sf,T,N,refs=bind();F=T*N
    out=[];data=[]
    for k,b in enumerate(z['blocks']):
        A=mf(98,8,b['chiral_98_by_8']);V=mf(98,6,b['invisible_98_by_6'])
        B=mf(98,2,b['two_rhs_bases_98_by_2'])
        partition(A,V,B)
        sg=1 if k==0 else -1
        def diff(M,u,v):
            return slot(M,u).scalarmul(sg)+slot(M,v)
        pairs=[(0,5),(2,4)]
        assert all(diff(A,u,v).is_zero_matrix for u,v in pairs)
        VH=[diff(V,u,v) for u,v in pairs]
        BH=[diff(B,u,v) for u,v in pairs]
        assert all(x.hstack(y).rank()==8 for x,y in zip(VH,BH))
        S=sf[k]['Si'].extract(list(range(8)),list(range(8)))
        K=[(sf[k]['K'][j]*F).extract(list(range(8)),list(range(6))) for j in (0,2)]
        G0=da(K[0])*S*K[0];G2=da(K[1])*S*K[1];G02=da(K[0])*S*K[1]
        M=[da(u)*S*b for b in BH for u in K]
        cols=list(range(6))
        def col(j):
            return M[0].extract(cols,[j]).hstack(*(d.extract(cols,[j]) for d in M[1:]))
        stats,cert=rank_one_check(col(0),col(1),(G0-G2,G02,da(G02)))
        data.append(dict(isotype=b['isotype'],**cert,phase=sg,
                         outer_cancelled_invisible_maps=[entries(x) for x in VH],
                         outer_cancelled_targets=[entries(x) for x in BH]))
        out.append(dict(isotype=b['isotype'],**stats,physical_invisible_rank_at_least=2))
    text=json.dumps(dict(data=data),separators=(',',':'))+'\n'
    rep=dict(schema='p05-six-graph-family-no-deficient-invisible-pair-v1',paired_columns_sha256=h,
             homogeneous_chiral_indices=HH,inhomogeneous_chiral_indices=II,
             homogeneous_outer_columns=HC,outer_no_division_by_chiral_rank=True,
             inspector='each active pair uses same P and physical W; if W has a kernel vector, the four pencil columns must annihilate P',
             result='each 2x2 invisible factor must be invertible on every admissible core plane if either tensor side solves the outer system',
             remaining_parameter_elimination='D(P) X = -D_visible(P), X=W^-1, D(P) stacks Q(P) B_1 and Q(P) B_2; D(P) is injective for any admissible P, so unique X if consistent',
             remaining_chiral_strata=[0,1,2,3,4],side_results=out,
             certificate_matrix_sha256=sha256(text.encode()).hexdigest(),
             scope='new exact obstruction for physical invisible rank 0 or 1, no decision for full-rank invisible pairs or on the bottom equations')
    with open(a.out,'w') as f:json.dump(rep,f,indent=2);f.write('\n')
    with open(a.matrix,'w') as f:f.write(text)


if __name__=='__main__':main()
