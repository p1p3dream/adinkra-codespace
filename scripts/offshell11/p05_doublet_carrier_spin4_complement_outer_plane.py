"""Exact rank-four outer plane and its coupled plane-only core test."""
import argparse
from hashlib import sha256
import json

from p05_doublet_carrier_spin4_complement_extended16 import bind,mf
from p05_doublet_carrier_spin4_complement_gram import kron
from p05_doublet_carrier_spin4_complement_invisible_lift import realify
from p05_doublet_carrier_spin4_returns import da,read,zeros
from p05_doublet_gauge_spin32 import eye,s
from p05_doublet_uncontracted_active_dual_star import inertia
from p05_six_silent_one_form_exact import dm
from sympy.polys.matrices import DomainMatrix


def entries(x):
    return [[i,j,str(x.domain.to_sympy(v))] for (i,j),v in sorted(x.to_dok().items())]


def reshape(x,m,n):
    assert x.shape==(m*n,1)
    return DomainMatrix.from_dok({divmod(i,n):v for (i,j),v in x.to_dok().items()},(m,n),x.domain)


def put(sol,index,n):
    return DomainMatrix.from_dok({(index[i],0):z for (i,j),z in sol.to_dok().items()},(n,1),sol.domain)


def solve(A,b):
    R,p=A.hstack(b).rref(method='GJ')
    n=A.shape[1]
    if n in p:return None
    sol=DomainMatrix.from_dok({(p[i],0):z for (i,j),z in R.to_dok().items() if j==n},(n,1),A.domain)
    assert A*sol==b
    return sol,len(p)


def outer_side(P,q,force):
    if force:
        ds=q['null_free_variable_indices']
        vv=[j for j,d in enumerate(ds) if d<144]
        F=mf(196,120,q['top_rectangle_full_map'])
        A0=F.extract(list(range(196)),vv)
    else:
        A0=mf(196,56,q['top_rectangle_reduced_map'])
        vv=list(range(56))
    B0=mf(196,1,q['top_rectangle_base'])
    R=[mf(6,14,t) for t in q['remaining_radical_coefficients_6_by_14_per_channel']]
    Q=kron(da(P)*R[0],dm(eye(14))).vstack(kron(da(P)*R[2],dm(eye(14))))
    ret=solve(realify(Q*A0),realify(-Q*B0))
    if ret is None:return None
    u,rank=ret
    Z=reshape(B0+A0*u,14,14)
    M=(R[0]*Z).hstack(R[2]*Z)
    assert (da(P)*M).is_zero_matrix
    Lift=None
    if force:
        ur=put(u,vv,120)
        Lift=mf(168,1,q['particular_solution'])+mf(168,120,q['null_basis'])*ur
        assert Lift.extract(list(range(144,168)),[0]).is_zero_matrix
        assert mf(88,168,q['graph_equations'])*Lift==mf(88,1,q['graph_rhs'])
    return M,Z,rank,entries(u),None if Lift is None else entries(Lift)


def actual_lift_plane(P,b,R):
    n=da(P).nullspace(divide_last=True).transpose()
    assert n.shape==(6,4)
    # K(real, imaginary) lies in row span(P^dagger), with the same
    # K as the archived graph affine map.
    dP=kron(dm(eye(2)),n.transpose())
    i=P.domain.from_sympy(s.I)
    D=dP.hstack(dP.scalarmul(i))
    x0=mf(168,1,b['particular_solution'])
    N=mf(168,120,b['null_basis'])
    F0=mf(196,120,b['top_rectangle_full_map'])
    Z0=mf(196,1,b['top_rectangle_base'])
    outer=kron(da(P)*R[0],dm(eye(14))).vstack(kron(da(P)*R[1],dm(eye(14))))
    L=(outer*F0).vstack(D*N.extract(list(range(144,168)),list(range(120))))
    b0=(-outer*Z0).vstack(-D*x0.extract(list(range(144,168)),[0]))
    A,y=realify(L),realify(b0)
    s0=solve(A,y)
    if s0 is None:
        k0=A.rank();k1=A.hstack(y).rank()
        assert k1==k0+1
        return dict(consistent=False,rank=k0,augmented_rank=k1)
    y0,k=s0
    X=x0+N*y0
    ds=X.to_dok()
    K=dm(s.SparseMatrix(2,6,{divmod(j,6):X.domain.to_sympy(ds.get((144+j,0),X.domain.zero)+
                                      i*ds.get((156+j,0),X.domain.zero)) for j in range(12)}))
    assert (K*n).is_zero_matrix
    V=K*P*(da(P)*P).inv()
    assert V*da(P)==K
    return dict(consistent=True,rank=k,augmented_rank=k,actual_invisible_factor=entries(V),
                affine_coordinates=entries(y0),original_unknowns=entries(X))


def main():
    p=argparse.ArgumentParser();p.add_argument('--out',required=True);p.add_argument('--matrix',required=True)
    a=p.parse_args()
    r,h=read('p05_doublet_carrier_spin4_complement_graph_family-20261202.json',
            '627af12e90ff11e460d9f617e58a6ac871b4861a22507a5b9fe24dcba4cac3da')
    q,hm=read('p05_doublet_carrier_spin4_complement_graph_family_matrix-20261202.json',r['certificate_matrix_sha256'])
    RR=[mf(6,14,t) for d in q['blocks'] for j,t in enumerate(d['remaining_radical_coefficients_6_by_14_per_channel']) if j in (0,2)]
    P=da(RR[0]).nullspace(divide_last=True).transpose()
    assert P.shape==(6,2) and P.extract([4,5],[0,1])==dm(eye(2))
    ss=[outer_side(P,b,True) for b in q['blocks']]
    zerolift=all(x is not None for x in ss)
    if not zerolift:ss=[outer_side(P,b,False) for b in q['blocks']]
    assert all(x is not None for x in ss)
    M=ss[0][0].hstack(ss[1][0])
    assert M.shape==(6,56) and (da(P)*M).is_zero_matrix
    rank=M.rank();assert rank==4
    cols=list(M.rref(method='GJ')[1]);rows=list(M.extract(list(range(6)),cols).transpose().rref(method='GJ')[1])
    det=M.extract(rows,cols).det();assert det
    sf,T,N,_=bind()
    GG=[]
    for t in sf:
        K=[x*T*N for x in t['K']]
        g={(i,j):da(K[i])*t['Si']*K[j] for i,j in [(0,0),(2,2),(0,2),(1,1)]}
        # The phase-normalization-free core equations concern the plane P.
        GG.append(g)
    assert (da(P)*GG[0][0,0]*P).is_zero_matrix
    phys=[actual_lift_plane(P,b,RR[2*j:2*j+2]) for j,b in enumerate(q['blocks'])]
    dd=[dict(graph_block=q['isotype'],rectangle=entries(l[1]),outer_matrix=entries(l[0]),
             affine_unknowns=l[3],reconstructed_original_unknowns=l[4]) for q,l in zip(q['blocks'],ss)]
    data=dict(plane=entries(P),plane_pivot_rows=[4,5],both_rectangles=dd,outer_M_rank4_minor=dict(rows=rows,columns=cols,determinant=str(M.domain.to_sympy(det))),
              physical_invisible_lift_on_this_plane=phys,
              core_plane_coefficient_matrices=[{f'{i}{j}':entries(x) for (i,j),x in g.items()} for g in GG])
    enc=json.dumps(data,separators=(',',':'))+'\n'
    result=dict(schema='p05-six-graph-outer-rank4-witness-v1',source_graph_receipt_sha256=h,source_graph_matrix_sha256=hm,
                exact_outer_rank=rank,outer_shape=list(M.shape),one_explicit_common_plane=True,
                graph_and_outer_with_zero_actual_invisible_lift=zerolift,
                chosen_plane_fails_coupled_core=True,chosen_plane_G00_compressed_rank=0,
                actual_invisible_lift_on_chosen_plane=[d['consistent'] for d in phys],
                actual_invisible_lift_rank_pairs=[[d['rank'],d['augmented_rank']] for d in phys],
                plane_only_core=[
                    'P^dagger G00 P>0', 'P^dagger (G00-G22) P=0', 'P^dagger G02 P=0',
                    'B=P^dagger (2G00-G11)P is positive rank one'],
                remaining_coupling='same plane with middle row w^dagger P^dagger R1 Z=0 for ker B vector w, and K ker(P^dagger)=0; normalization produces the 20 core quadratics',
                excluded_plane_stratum='any plane meeting either outer Kraus kernel, as Gaa_P would be singular',
                witness_matrix_sha256=sha256(enc.encode()).hexdigest(),
                scope='exact rank4 counterexample to an unconditional outer rank floor; not a full coupled witness; no new root or bottom test')
    with open(a.matrix,'w') as f:f.write(enc)
    with open(a.out,'w') as f:json.dump(result,f,indent=2);f.write('\n')


if __name__=='__main__':main()
