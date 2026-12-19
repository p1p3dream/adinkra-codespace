"""Exclude rank-deficient complex multipliers in either saturated cross pencil."""
from hashlib import sha256
from itertools import combinations
import argparse
import json
from pathlib import Path

from p05_doublet_carrier_spin4_complement_extended16 import mf
from p05_doublet_carrier_spin4_returns import read
from p05_doublet_gauge_spin32 import s
from p05_six_silent_one_form_exact import dm


def branch(b):
    P=mf(6,6,b['six_square_const'])
    R=mf(18,6,b['six_square_symbol_right'])*P.inv()
    blocks=[R.extract(list(range(6*i,6*i+6)),list(range(6))).to_Matrix() for i in range(3)]
    def system(u):
        C=s.Matrix.vstack(*[(r[:,2*k:2*k+2]*u).T for r in blocks for k in range(3)])
        return C.row_join(s.eye(3).reshape(9,1))
    t=s.Symbol('t')
    finite=[dm(system(s.Matrix([1,k]))) for k in range(7)]
    rhs_cols=list(range(7))
    lag=[s.prod((t-j)/s.Integer(k-j) for j in range(7) if j!=k) for k in range(7)]
    # Each maximal augmented minor has degree <=6; integer interpolation is exact.
    common=None;cert=[]
    for rows in combinations(range(9),7):
        values=[c.domain.to_sympy(c.extract(list(rows),rhs_cols).det()) for c in finite]
        if all(x==0 for x in values):continue
        p=s.Poly(sum(x*l for x,l in zip(values,lag)),t,extension=s.I).monic()
        new=p if common is None else common.gcd(p).monic()
        if common!=new:
            cert.append(dict(rows=rows,monic_minor=list(map(str,p.all_coeffs()))))
        common=new
        if common.degree()<=4:break
    assert common.degree()==4
    roots=s.roots(common.as_expr(),t)
    assert len(roots)==4 and sum(roots.values())==4
    special=[]
    for z in sorted(roots,key=str):
        a=dm(system(s.Matrix([1,z])));c=a.extract(list(range(9)),list(range(6)))
        ranks=[c.rank(),a.rank()];assert ranks==[5,6]
        special.append(dict(u=[1,str(z)],ranks=ranks))
    a=dm(system(s.Matrix([0,1]))); ranks=[a.extract(list(range(9)),list(range(6))).rank(),a.rank()]
    assert ranks==[6,7]
    return dict(side=b['isotype'],finite_minor_certificate=cert,
                monic_gcd=list(map(str,common.all_coeffs())),finite_exceptions=special,infinity=ranks)


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--out',type=Path,required=True)
    args=ap.parse_args()
    cert,h=read('p05_doublet_carrier_rank3_cross_pencil-20261202.json',
                '0ee7b10fbb2fe3ddd1b3070289f52cfe4ee15855f0082eec4013cf9e98bf4021')
    matrix,mh=read('p05_doublet_carrier_rank3_cross_pencil_matrix-20261202.json',cert['matrix_sha256'])
    result=dict(source_sha256=h,matrix_sha256=mh,checks=[branch(b) for b in matrix['individual']],
                conclusion='Rank <=3 in I-diag(Y,Y,Y)R requires rank Y=2. For rank one, Y=u v^T, the correction has image in a 3-plane with basis e_i tensor u and must act as identity there. v^T R_i (e_k tensor u)=delta_ik is inconsistent on all projective u. Y=0 leaves rank six. Neither existence for rank-two Y nor exclusion of saturation is asserted.')
    blob=(json.dumps(result,indent=2)+'\n').encode();args.out.write_bytes(blob);print(sha256(blob).hexdigest())
if __name__=='__main__':
    main()
