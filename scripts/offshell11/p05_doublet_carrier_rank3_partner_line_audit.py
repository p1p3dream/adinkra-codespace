"""Independent literal rebuild and symbolic verification of the partner-line proof."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from p05_doublet_carrier_spin4_complement_extended16 import bind, entries, mf
from p05_doublet_carrier_rank3_cross_pencil import bind_cross
from p05_doublet_carrier_spin4_returns import read
from p05_doublet_gauge_spin32 import s


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    f,fh=read('six-rank-three-partner-line-20261202.json')
    cr,ch=read('p05_doublet_carrier_rank3_cross_pencil-20261202.json',f['cross_sha256'])
    cm,cmh=read('p05_doublet_carrier_rank3_cross_pencil_matrix-20261202.json',cr['matrix_sha256'])
    assert cmh==f['matrix_sha256']
    sf,_,_,_=bind()
    jt,th=read('p05_doublet_carrier_spin4_complement_joint_transfer-20261202.json')
    tm,tmh=read('p05_doublet_carrier_spin4_complement_joint_transfer_matrix-20261202.json',jt['witness_matrix_sha256'])
    raw=[bind_cross(i,d,tm) for i,d in enumerate(sf)]
    assert json.loads(json.dumps(raw))==cm['individual']
    O=[0,1,2,3,12,13,14,15]; I=list(range(4,12))
    channels_outer=[0,1,4,5]; mid=[2,3]
    Ds=[mf(16,6,d['mismatch_adjoint_join']) for d in raw]
    Rs=[mf(18,16,d['inv_elimination_basis'])*mf(16,16,d['invertible_constant_T0']).inv() for d in raw]
    M=[D.extract(list(range(16)),mid) for D in Ds]
    assert M[0].rank()==M[1].rank()==M[0].hstack(M[1]).rank()==2
    T=s.Symbol('t')
    ring=s.QQ_I
    rec=[]
    for i,(D,R,case) in enumerate(zip(Ds,Rs,f['cases'])):
        assert D.extract(I,channels_outer).is_zero_matrix and D.extract(O,mid).is_zero_matrix
        rout=R.extract(list(range(18)),O)
        supported=sorted({j for (j,l) in rout.to_dok() if j//6!=1})
        assert supported==[0,1,12,13]
        E=rout.extract(supported,list(range(8)))
        H=E*D.extract(O,channels_outer);B=E*Ds[1-i].extract(O,channels_outer)
        assert entries(E)==case['outer_basis'] and entries(H)==case['H'] and entries(B)==case['B']
        assert B.det() and str(B.domain.to_sympy(B.det()))==case['B_det']
        Bi=B.inv().to_Matrix(); Hp=H.to_Matrix()
        def direct(g):
            # Construct Z and stack column blocks directly over Q(i)[t];
            # no interpolation, no choice of saturated multiplier.
            z=s.diag(g,g)*Bi
            w=z*Hp
            return (w[:,:2].col_join(w[:,2:])).row_join(z[:,:2].col_join(z[:,2:]))
        af=direct(s.Matrix([[1,T]]))
        pol=lambda c:s.Poly.from_list([s.sympify(v) for v in c],gens=T,domain=ring)
        witness=s.Poly(0,T,domain=ring)
        for cell in case['finite_minors']:
            det=s.Poly(af.extract(cell['rows'],cell['cols']).det(method='domain-ge'),T,domain=ring)
            assert det==pol(cell['coeffs']) and det.degree()<=3
            witness+=det*pol(cell['bezout_coeffs'])
        assert witness==s.Poly(1,T,domain=ring)
        ai=direct(s.Matrix([[0,1]]))
        assert ai==mf(4,4,case['infinity_augmented_matrix']).to_Matrix()
        det=ai.det()
        assert det and det==s.sympify(case['infinity_det'])
        rec.append(dict(saturated_side=raw[i]['isotype'],partner_outer_determinant=case['B_det'],
                        finite_minor_count=len(case['finite_minors']),affine_bezout_identity=1,
                        infinity_rank=4))
    out=dict(schema='p05-rank-three-partner-line-independent-audit-v1',
             partner_line_receipt_sha256=fh,raw_transfer_sha256=tmh,
             rebuilt_both_literal_cross_maps=True,shared_middle_graph_rank=2,orientations=rec,
             scope='confirms saturated partner ranks zero and one; does not test s<=1 on both sides')
    b=(json.dumps(out,indent=2)+'\n').encode()
    a.out.write_bytes(b);print(sha256(b).hexdigest())


if __name__=='__main__':
    main()
