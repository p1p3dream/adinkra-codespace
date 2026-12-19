"""Exact chiral-free cross reduction for the saturated rank-three border."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from p05_doublet_carrier_spin4_complement_extended16 import TYPES, bind, entries, mf
from p05_doublet_carrier_spin4_complement_rank4 import flatten
from p05_doublet_carrier_spin4_returns import da, read
from p05_doublet_gauge_spin32 import s
from p05_six_silent_one_form_exact import dm


def zerospace(A):
    return A.nullspace(divide_last=True).transpose()


def bind_cross(side, d, transfer):
    ty = TYPES[side]
    raw = transfer['blocks'][ty]
    vis = list(range(2,18)); inv = [(18,19),(0,1)][side]
    rows = d['rows']; cols = sorted(set(range(30))-set(rows))
    ri={p:i for i,p in enumerate(rows)}
    ci={p:i for i,p in enumerate(cols)}
    base = mf(30,30,raw['base']).extract(rows,cols)
    X = [k.vstack(z).extract(list(range(16)),vis) for k,z in zip(d['K'],d['Z'])]
    fst = flatten(X[0]).hstack(*(flatten(a) for a in X[1:]))
    piv = list(fst.transpose().rref(method='GJ')[1])
    assert len(piv) == 3
    square = fst.extract(piv,list(range(3))).inv()
    chiral = {}
    mixed = {r:{} for r in inv}
    for ij,j,e in raw['transfer']:
        i,l = divmod(ij,30)
        if i not in ri or l not in ci:
            continue
        j = transfer['selected_high_rows'][j]; e=s.sympify(e)
        if j<288:
            assert j//144 == side
            chiral[(j%144)*16+ri[i],ci[l]]=e
        elif j>=296:
            a,b=divmod(j-296,20)
            assert a in vis and b in inv
            mixed[b][16*ri[i]+a-2,ci[l]]=e
        else:
            raise ValueError('unexpected cross term from a fixed-zero block')
    coefficient_stack=dm(s.SparseMatrix(16*144,14,chiral))
    probes=zerospace(coefficient_stack)
    assert coefficient_stack.rank()==8 and probes.shape==(14,6)
    assert probes.rank()==6 and (coefficient_stack*probes).is_zero_matrix
    coeff=[]
    for b in inv:
        linear=dm(s.SparseMatrix(256,14,mixed[b]))
        coords=square*linear.extract(piv,list(range(14)))
        assert coords.rank()==3 and fst*coords==linear
        coeff.append(coords)

    p0=base*probes
    top=p0.extract(list(range(14)),list(range(6)))
    graph=d['L'].extract([14,15],list(range(14)))
    assert top.rank()==6 and p0.extract([14,15],list(range(6)))==graph*top
    T=[da(k.extract(list(range(14)),vis))*d['Si']*top for k in d['K']]
    Q=[(graph*k-z).extract([0,1],vis) for k,z in zip(d['K'],d['Z'])]
    delta=da(Q[0]).hstack(*(da(a) for a in Q[1:]))
    assert delta.rank()==6
    # Entries of H33[visible,b] = U J z_b^dagger. In the saturated
    # radical, inverse M cancels J, leaving only 1/(4,2,4).
    e=[]
    for c in coeff:
        r=c*probes
        v=[r.extract([j],list(range(6))).scalarmul(s.Rational(1,w))
           for j,w in enumerate((4,2,4))]
        e.append(v[0].hstack(*v[1:]))
    invmap=e[0].vstack(e[1])
    assert invmap.rank()==2
    E=zerospace(invmap)
    assert E.shape==(18,16) and E.rank()==16 and (invmap*E).is_zero_matrix
    T0=T[0].hstack(*T[1:])*E
    assert T0.rank()==16
    # Quotient by the fixed image of Delta. Ten rows are independent of
    # the multiplier; six columns remain in the image of Delta.
    perp=delta.transpose().nullspace(divide_last=True)
    assert perp.rank()==10 and (perp*delta).is_zero_matrix
    fixed=perp*T0
    F=zerospace(fixed)
    assert fixed.rank()==10 and F.shape==(16,6) and F.rank()==6
    dp=list(delta.transpose().rref(method='GJ')[1])
    P=delta.extract(dp,list(range(6))).inv()*(T0*F).extract(dp,list(range(6)))
    assert delta*P==T0*F and P.rank()==6
    R=E*F
    assert R.rank()==6
    return dict(isotype=ty,invisible_rows=inv,raw_chiral_coefficient_stack=entries(coefficient_stack),
                chiral_free_probes=entries(probes),visible_invisible_factor_coefficients=[entries(c) for c in coeff],
                base_cross_probes=entries(p0),mismatch_adjoint_join=entries(delta),
                inverse_weight_invisible_map=entries(invmap),inv_elimination_basis=entries(E),invertible_constant_T0=entries(T0),
                unchanged_quotient_rows=entries(perp),quotient_null_basis=entries(F),
                six_square_const=entries(P),six_square_symbol_right=entries(R),
                pencil='P - diag(Y,Y,Y) R, for complex Y of shape (2,6)')


def joint_pencil(data):
    d = [mf(16,6,a['mismatch_adjoint_join']) for a in data]
    T = [mf(16,16,a['invertible_constant_T0']) for a in data]
    E = [mf(18,16,a['inv_elimination_basis']) for a in data]
    D = d[0].hstack(d[1])
    p = list(D.rref(method='GJ')[1])
    assert len(p)==10
    G = D.extract(list(range(16)),p)
    ix = list(G.transpose().rref(method='GJ')[1])
    Gi = G.extract(ix,list(range(10))).inv()
    Dcoords = [Gi*a.extract(ix,list(range(6))) for a in d]
    assert all(G*a==b for a,b in zip(Dcoords,d))
    Q = G.transpose().nullspace(divide_last=True)
    assert Q.rank()==6 and (Q*D).is_zero_matrix
    T0 = T[0].hstack(T[1])
    F = zerospace(Q*T0)
    assert F.shape==(32,26) and F.rank()==26
    P = Gi*(T0*F).extract(ix,list(range(26)))
    assert G*P==T0*F and P.rank()==10
    R = [e*F.extract(list(range(16*i,16*(i+1))),list(range(26))) for i,e in enumerate(E)]
    return dict(constant_10_by_26=entries(P),joint_graph_basis_columns=p,
                graph_in_joint_coordinates=[entries(a) for a in Dcoords],
                symbol_right_18_by_26=[entries(a) for a in R],
                joint_quotient_null_basis=entries(F),
                condition='rank(P - D_L diag(Y_L,Y_L,Y_L) R_L - D_R diag(Y_R,Y_R,Y_R) R_R) <= 7')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--matrix',type=Path,required=True)
    a=p.parse_args()
    sf,_,_,refs=bind()
    r,h=read('p05_doublet_carrier_spin4_complement_joint_transfer-20261202.json',refs['joint_transfer_receipt_sha256'])
    m,hm=read('p05_doublet_carrier_spin4_complement_joint_transfer_matrix-20261202.json',refs['joint_transfer_matrix_sha256'])
    data=[bind_cross(i,d,m) for i,d in enumerate(sf)]
    b=(json.dumps(dict(individual=data,joint=joint_pencil(data)),separators=(',',':'))+'\n').encode()
    a.matrix.write_bytes(b)
    out=dict(schema='p05-rank-three-saturated-cross-pencil-v1',**refs,
             common_chiral_free_probe_dimensions=[6,6],
             whole_cross_invisible_terms_factor_through_same_three_square_channels=True,
             t0_constant_ranks=[16,16],fixed_quotient_ranks=[10,10],
             saturated_rank_three_requires_graph_stack_restricted_to_U_rank=3,
             saturated_rank_three_requires_reduced_six_square_pencil_rank_at_most=3,
             both_saturated_requires_joint_pencil_shape=[10,26],
             both_saturated_requires_joint_pencil_rank_at_most=7,
             unresolved='shared visible-plane solution of the two cross relations and core equations; no exclusion for arbitrary s=2',
             matrix_sha256=sha256(b).hexdigest())
    a.out.write_text(json.dumps(out,indent=2)+'\n')


if __name__=='__main__':
    main()
