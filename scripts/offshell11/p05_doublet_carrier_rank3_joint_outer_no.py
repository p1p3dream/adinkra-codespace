"""Exact rank floor for both-saturated 10x26 cross pencil."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from p05_doublet_carrier_spin4_complement_extended16 import entries, mf
from p05_doublet_carrier_spin4_returns import read


OUTER=list(range(4))+list(range(12,16))
INNER=list(range(4,12))
OUTER_CHANNEL_ROWS=[0,1,12,13]
OUTER_OTHER_ROWS=list(range(2,6))+list(range(14,18))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--matrix',type=Path,required=True)
    a=p.parse_args()
    r,h=read('p05_doublet_carrier_rank3_cross_pencil-20261202.json',
             '0ee7b10fbb2fe3ddd1b3070289f52cfe4ee15855f0082eec4013cf9e98bf4021')
    m,hm=read('p05_doublet_carrier_rank3_cross_pencil_matrix-20261202.json',r['matrix_sha256'])
    d=[]; t=[]; eb=[]; e=[]; mid=[]; invdata=[]
    for side in m['individual']:
        D=mf(16,6,side['mismatch_adjoint_join'])
        T=mf(16,16,side['invertible_constant_T0'])
        E=mf(18,16,side['inv_elimination_basis'])
        assert T.rank()==16 and D.rank()==6 and E.rank()==16
        Ti=T.inv()
        R=E*Ti
        assert D.extract(INNER,[0,1,4,5]).is_zero_matrix
        assert D.extract(OUTER,[2,3]).is_zero_matrix
        M=D.extract(list(range(16)),[2,3])
        assert M.rank()==2
        assert R.extract(OUTER_OTHER_ROWS,OUTER).is_zero_matrix
        A=R.extract(OUTER_CHANNEL_ROWS,OUTER)
        assert A.rank()==4
        d.append(D);t.append(T);eb.append(E);mid.append(M);e.append(A)
        invdata.append(dict(isotype=side['isotype'],T0_inverse=entries(Ti),
            normalized_symbol=entries(R),middle_readout=entries(M),
            outer_row_basis=entries(A)))

    joined_mid=mid[0].hstack(mid[1])
    assert joined_mid.rank()==2
    mr=list(mid[0].transpose().rref(method='GJ')[1])
    mu=mid[0].extract(mr,[0,1]).inv()*mid[1].extract(mr,[0,1])
    assert mid[0]*mu==mid[1] and mu.det()
    basis=e[0].vstack(e[1])
    det=basis.det()
    assert basis.shape==(8,8) and det

    # Verify that the archived 10x26 pencil is the same rank condition,
    # not a different quotient with a stronger hypothesis.
    J=m['joint']
    D=d[0].hstack(d[1])
    G=D.extract(list(range(16)),J['joint_graph_basis_columns'])
    T=t[0].hstack(t[1])
    H=G.transpose().nullspace(divide_last=True)
    F=mf(32,26,J['joint_quotient_null_basis'])
    assert G.rank()==10 and H.rank()==6 and (H*D).is_zero_matrix
    assert (H*T).rank()==6 and F.rank()==26 and (H*T*F).is_zero_matrix
    P=mf(10,26,J['constant_10_by_26'])
    assert G*P==T*F
    for i in range(2):
        Di=mf(10,6,J['graph_in_joint_coordinates'][i])
        Ri=mf(18,26,J['symbol_right_18_by_26'][i])
        assert G*Di==d[i] and Ri==eb[i]*F.extract(list(range(16*i,16*(i+1))),list(range(26)))

    arrays=dict(individual=invdata,outer_stack=entries(basis),outer_stack_inverse=entries(basis.inv()),
                right_middle_from_left=entries(mu),outer_coordinates=OUTER,middle_coordinates=INNER,
                selector_rows_of_outer_channels=OUTER_CHANNEL_ROWS)
    blob=(json.dumps(arrays,separators=(',',':'))+'\n').encode()
    a.matrix.write_bytes(blob)
    rec=dict(schema='p05-rankthree-both-saturated-joint-outer-no-v1',source_pencil_sha256=h,
             source_pencil_matrix_sha256=hm,common_middle_readout_rank=2,
             outer_stack_determinant=str(basis.domain.to_sympy(det)),
             outer_support_intersection_dimension=0,common_left_nullity_upper_bound=2,
             untranslated_pencil_rank_lower_bound=14,joint_quotient_rank_lower_bound=8,
             required_joint_quotient_rank_upper_bound=7,
             scope='excludes rank three with both graph mismatches saturated for fixed c=0 returns; all multiplier ranks, complex locus, any metric signature. One-sided saturation and other mismatch pairs are not tested.',
             matrix_sha256=sha256(blob).hexdigest())
    out=(json.dumps(rec,indent=2)+'\n').encode()
    a.out.write_bytes(out)
    print(sha256(out).hexdigest())


if __name__=='__main__':
    main()
