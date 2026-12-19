"""Pivot-free metric verification and registered cross/Schur readout at s=2."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from p05_doublet_carrier_rank3_saturated import hblocks
from p05_doublet_carrier_spin4_complement_extended16 import TYPES, bind, entries, mf
from p05_doublet_carrier_spin4_complement_invisible_lift import realify
from p05_doublet_carrier_spin4_complement_rank4 import flatten
from p05_doublet_carrier_spin4_returns import da, read, zeros
from p05_doublet_gauge_spin32 import eye, s
from p05_six_chiral_regular_pencil import inspect as inspect_regular_chiral
from p05_six_rank_three_metric_probes import recover
from p05_six_silent_one_form_exact import dm


def graph_project(L):
    gram=L*da(L)
    if L.shape!=(2,9) or not gram.det():
        raise ValueError('this readout requires rank-two graph mismatch')
    W=da(L)*gram.inv()
    Pi=dm(eye(9))-W*L
    assert L*W==dm(eye(2)) and (L*Pi).is_zero_matrix and Pi==da(Pi)
    return W,Pi


def bind_side(sd,U):
    g=sd['L'].extract([14,15],list(range(14)))
    vs=[k*U for k in sd['K']]
    ls=[(g*k-z)*U for k,z in zip(sd['K'],sd['Z'])]
    return vs[0].hstack(*vs[1:]),ls[0].hstack(*ls[1:]),sd['Si'],g


def square(V,L,Si,X):
    F=V.vstack(-L); S=Si.inv(); M=hblocks(X).inv()
    return S.hstack(zeros(14,2)).vstack(zeros(2,16))-F*M*da(F)


def cross_condition(V,L,Si,X,b,d):
    W,Pi=graph_project(L)
    C=hblocks(X)-da(V)*Si*V
    return Pi*(da(V)*Si*b-C*W*d)


def cross_readout(V,L,Si,X,b,d):
    W,Pi=graph_project(L)
    E=hblocks(X)
    C=E-da(V)*Si*V
    if not (Pi*C*Pi).is_zero_matrix:
        raise ValueError('full saturated core residual does not vanish')
    v=da(V)*Si*b-C*W*d
    if not (Pi*v).is_zero_matrix:
        return None
    f=b+V*W*d
    x=Si*f
    y=da(W)*v
    q=x.vstack(y)
    pairing=da(f)*Si*f-da(d)*da(W)*E*W*d
    assert da(b.vstack(d))*q==pairing and pairing==da(pairing)
    return q,pairing


def unflat(v,n,m):
    assert v.shape==(n*m,1)
    return dm(s.SparseMatrix(n,m,{divmod(i,m):v.domain.to_sympy(z)
                                  for (i,j),z in v.to_dok().items()}))


def unreal(v,n,m):
    assert v.shape==(2*n*m,1)
    return unflat(v.extract(list(range(n*m)),[0])+
                  v.extract(list(range(n*m,2*n*m)),[0]).scalarmul(s.I),n,m)


def scalar_columns(n):
    return (dm(eye(n)).extract(list(range(n)),[i]) for i in range(n))


def literal_cross(k,sd,bit,X,ext,cap,transfer):
    """Eliminate all 14 literal cross columns, before the Schur equations."""
    V,L,Si,graph=bit
    row=ext['quad_rows']
    all_col=sorted(set(range(30))-set(row))
    assert all_col==sorted(ext['exterior_rows']+ext['other_rows'])
    ext_idx=[all_col.index(j) for j in ext['exterior_rows']]
    other_idx=[all_col.index(j) for j in ext['other_rows']]
    E=mf(64,64,ext['exterior_cross_from_chiral_offdiagonal_64_square'])
    P=mf(384,64,ext['other_chiral_cross_from_exterior_384_by_64'])
    terms=[mf(3,14,d) for d in cap['visible_invisible_factor_coefficients']]
    J=X.inv()
    F=V.vstack(-L)
    B=mf(30,30,transfer['blocks'][TYPES[k]]['base']).extract(row,all_col)
    ex0=B.extract(list(range(16)),ext_idx)
    D0=mf(2,2,ext['exterior_base_two_square'])

    def shift(A):
        b=A.extract(list(range(14)),list(range(14)))
        return b.vstack(A.extract([14,15],list(range(14)))-graph*b)

    def embed(z0,z1):
        data={(i,col):z.domain.to_sympy(v)
              for z,cols in ((z0,ext_idx),(z1,other_idx))
              for (i,j),v in z.to_dok().items() for col in [cols[j]]}
        return dm(s.SparseMatrix(16,14,data))

    def invisible(z,q):
        # z denotes the three entries of the conjugated invisible row.
        rows=list(range(14))
        col=J*z
        t=[col*terms[q].extract([i],rows) for i in range(3)]
        return F*t[0].vstack(*t[1:])

    def condition(s0):
        v=cross_condition(V,L,Si,X,s0.extract(list(range(14)),list(range(14))),
                           s0.extract([14,15],list(range(14))))
        return realify(flatten(v))

    D=[shift(embed(unreal(v,16,2),unreal(P*v,16,12))) for v in scalar_columns(64)]
    D.extend(invisible(z.scalarmul(t),q) for q in range(2)
             for t in (1,s.I) for z in scalar_columns(3))
    bs=shift(B)
    C=[condition(a) for a in D]
    C=C[0].hstack(*C[1:])
    rhs=-condition(bs)
    G,p=C.hstack(rhs).rref(method='GJ')
    rho=len(p)-(76 in p)
    if 76 in p:
        return dict(consistent=False,linear_rank=rho,augmented_rank=rho+1)
    out=dict(consistent=True,linear_rank=rho,augmented_rank=rho,remaining_real_coordinates=76-rho)
    gd=G.to_dok()
    a0=dm(s.SparseMatrix(76,1,{(j,0):G.domain.to_sympy(gd[i,76])
                               for i,j in enumerate(p) if (i,76) in gd}))
    free=sorted(set(range(76))-set(p))
    kk={(j,i):1 for i,j in enumerate(free)}
    kk.update({(j,i):-G.domain.to_sympy(gd[k,f])
               for i,f in enumerate(free) for k,j in enumerate(p) if (k,f) in gd})
    An=dm(s.SparseMatrix(76,len(free),kk))
    assert C*a0==rhs and (C*An).is_zero_matrix

    def cross_of(y,bs):
        for i,a in enumerate(D):
            bs=bs+a.scalarmul(y[i,0].element)
        return bs

    if free:
        af=cross_of(a0,bs)
        free_b=[cross_of(An.extract(list(range(76)),[i]),zeros(16,14))
                for i in range(len(free))]
        out.update(free_coordinate_indices=free,particular_coefficients=entries(a0),
                   coefficient_kernel=entries(An),exterior_affine_constant=entries(af.extract(list(range(16)),ext_idx)),
                   exterior_affine_directions=[entries(q.extract(list(range(16)),ext_idx)) for q in free_b])
    else:
        bs=cross_of(a0,bs)
        top=bs.extract(list(range(14)),ext_idx)
        bot=bs.extract([14,15],ext_idx)
        result=cross_readout(V,L,Si,X,top,bot)
        assert result is not None
        _,schur=result
        # Undo the graph shift before applying the pinned exterior map.
        ch=top.vstack(bot+graph*top)-ex0
        off=unreal(E.inv()*realify(flatten(ch)),4,8)
        ids=ext['spectator_slices_on_bottom_eight']
        slices=[off.extract(list(range(4)),q) for q in ids]
        out.update(exterior_schur_residual=entries(schur-D0),
                   exterior_schur_matches=schur==D0,off_diagonal_chiral_rank=off.rank(),
                   chiral_internal_support_rank=slices[0].vstack(slices[1]).rank())
        if schur==D0:
            if off.rank()==4:
                out['exterior_chiral_slice_gate']=inspect_regular_chiral(
                    *(z.to_Matrix() for z in slices))
            else:
                out['exterior_chiral_slice_gate']={'trace_lift':'not decided',
                    'reason':'the regular rank-four gate does not apply at lower off-diagonal rank'}
    return out


def review(U):
    if U.shape!=(20,3) or U.rank()!=3 or not U.extract([0,1,18,19],[0,1,2]).is_zero_matrix:
        raise ValueError('input must be a visible rank-three factor in the literal 20 rows')
    sf,_,_,_=bind()
    sides=[bind_side(d,U) for d in sf]
    rs=[L.rank() for _,L,_,_ in sides]
    if 2 not in rs:
        return dict(mismatch_ranks=rs,status='no saturated side')
    V,L,Si,_=sides[rs.index(2)]
    X=recover(L,da(V)*Si*V)
    result=[]
    for name,r,(V,L,Si,g) in zip(TYPES,rs,sides):
        row=dict(isotype=name,mismatch_rank=r)
        if r==2:
            W,Pi=graph_project(L)
            C=hblocks(X)-da(V)*Si*V
            row['saturated_full_core_residual_rank']=(Pi*C*Pi).rank()
        if X.det():
            row['literal_16_square_rank']=square(V,L,Si,X).rank()
        result.append(row)
    if X.det() and all(t['literal_16_square_rank']<=9 for t in result):
        if all(t.get('saturated_full_core_residual_rank',0)==0 for t in result):
            er,_=read('p05_doublet_carrier_rank3_exterior_chiral-20261202.json')
            em,_=read('p05_doublet_carrier_rank3_exterior_chiral_matrix-20261202.json',er['matrix_sha256'])
            cr,_=read('p05_doublet_carrier_rank3_cross_pencil-20261202.json')
            cm,_=read('p05_doublet_carrier_rank3_cross_pencil_matrix-20261202.json',cr['matrix_sha256'])
            tr,_=read('p05_doublet_carrier_spin4_complement_joint_transfer-20261202.json')
            tm,_=read('p05_doublet_carrier_spin4_complement_joint_transfer_matrix-20261202.json',tr['witness_matrix_sha256'])
            for i,row in enumerate(result):
                if row['mismatch_rank']==2:
                    row['literal_all_cross_columns']=literal_cross(i,sf[i],sides[i],X,em[i],cm['individual'][i],tm)
    return dict(mismatch_ranks=rs,common_inverse_metric=entries(X),metric_is_nonsingular=bool(X.det()),
                square_tests=result,scope='one common metric, both square caps and conditional saturated-side cross tests; not a roster pass')


def controls():
    cases=[]
    for X0 in (s.diag(2,2,2),s.diag(2,2,-2),s.diag(2,-2,-2)):
        X=dm(X0); E=hblocks(X)
        V=dm(s.eye(14)[:,:9])
        L=dm(s.SparseMatrix(2,9,{(0,0):1,(0,8):1,(1,1):s.I,(1,7):1}))
        W,Pi=graph_project(L)
        R=dm(s.SparseMatrix(2,9,{(0,4):1,(1,3):s.I,(0,2):1}))
        C=(da(L)*R+da(R)*L).scalarmul(s.Rational(1,11))
        G=E-C
        Si=dm(s.diag(G.to_Matrix(),1,-1,1,1,-1))
        assert Si.det() and (Pi*C*Pi).is_zero_matrix and not C.is_zero_matrix
        assert recover(L,da(V)*Si*V)==X
        S=square(V,L,Si,X)
        assert S.rank()==9
        A=dm(s.SparseMatrix(16,2,{(0,0):1,(4,0):s.I,(14,0):2,(7,1):1,(15,1):1}))
        B=S*A
        b=B.extract(list(range(14)),[0,1]);d=B.extract([14,15],[0,1])
        assert not d.is_zero_matrix and (cross_condition(V,L,Si,X,b,d)).is_zero_matrix
        q,ext=cross_readout(V,L,Si,X,b,d)
        assert S*q==B and ext==da(A)*S*A
        # An actual kernel vector in the cross block is rejected; the test
        # therefore does not conflate the Schur value with compatibility.
        N=S.nullspace(divide_last=True).transpose()
        mutate=N.extract(list(range(16)),[0]).hstack(zeros(16,1))
        bad=B+mutate
        bm=bad.extract(list(range(14)),[0,1]); dd=bad.extract([14,15],[0,1])
        assert not (cross_condition(V,L,Si,X,bm,dd)).is_zero_matrix
        assert cross_readout(V,L,Si,X,bm,dd) is None
        cases.append(dict(inverse_metric=entries(X),core_rank=C.rank(),square_rank=9,
                          nonzero_graph_tail=True,exterior_readout=entries(ext),
                          incompatible_cross_mutation_detected=True))
    return cases


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--factor',type=Path,help='Gaussian rational visible factor, sparse [row,col,value] triples')
    a=p.parse_args()
    _,h=read('six-rank-three-metric-probes-20261202.json')
    _,r=read('p05_doublet_carrier_rank3_exterior_chiral-20261202.json',
             '28a0480a8cd9cdf9dd72faf94a9d3c40c32d487c28df19e36c885598fb75cfd8')
    _,k=read('six-chiral-regular-pencil-20261202.json')
    receipt=dict(schema='p05-rank-three-pivot-free-border-readout-v1',
                 metric_probe_receipt_sha256=h,exterior_receipt_sha256=r,
                 regular_chiral_gate_receipt_sha256=k,
                 synthetic_consistent_and_inconsistent_controls=controls(),
                 recovery_uses_one_saturated_side_no_metric_fit=True,
                 scope='exact cross and Schur evaluator for a given saturated factor; synthetic controls are not tensor candidates')
    if a.factor:
        f=a.factor.read_bytes()
        receipt['factor_sha256']=sha256(f).hexdigest()
        receipt['actual_square_review']=review(mf(20,3,json.loads(f)))
    b=(json.dumps(receipt,indent=2)+'\n').encode()
    a.out.write_bytes(b)
    print(sha256(b).hexdigest())


if __name__=='__main__':
    main()
