"""Exact rank-two floor on the augmented six-probe mismatch at rank three."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from p05_doublet_carrier_spin4_complement_extended16 import entries, mf
from p05_doublet_carrier_spin4_returns import read
from p05_doublet_gauge_spin32 import s
from p05_six_silent_one_form_exact import dm


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    r,h=read('p05_doublet_carrier_rank3_probe_square-20261202.json',
             'cd29bf17817825413221d2ccbcef741ccfe4e58f89964e40ae467b5a27e534e5')
    c,ch=read('p05_doublet_carrier_rank3_cross_pencil-20261202.json')
    w,wh=read('p05_doublet_carrier_rank3_cross_pencil_matrix-20261202.json',c['matrix_sha256'])
    assert wh==r['source_cross_matrix_sha256']
    cases=[]
    for d in w['individual']:
        D=mf(16,6,d['mismatch_adjoint_join'])
        T=mf(16,16,d['invertible_constant_T0'])
        E=mf(18,16,d['inv_elimination_basis'])
        R=E*T.inv()
        G=R*D
        # For common y (6 coords) and g (2 coords), impose
        # diag(y,y,y) R Delta - diag(g,g,g) = 0.
        coeff={}
        for k in range(3):
            for j in range(6):
                for v in range(6):
                    z=G[6*k+v,j].element
                    if z:
                        coeff[6*k+j,v]=G.domain.to_sympy(z)
                if j//2==k:
                    coeff[6*k+j,6+j%2]=-1
        A=dm(s.SparseMatrix(18,8,coeff))
        pin=list(A.transpose().rref(method='GJ')[1])
        assert len(pin)==8
        P=A.extract(pin,list(range(8)))
        assert P.det()
        cases.append(dict(isotype=d['isotype'],coefficients=entries(A),rank=8,
                          minor_rows=pin,minor_det=str(P.domain.to_sympy(P.det())),
                          minor_inverse=entries(P.inv())))
    out=dict(schema='p05-rank-three-augmented-six-probe-rank-floor-v1',source_probe_square=h,
             source_cross_pencil_sha256=ch,source_cross_matrix_sha256=wh,cases=cases,
             any_rank_three_visible_factor_has_augmented_mismatch_rank_at_least_two=True,
             under_fixed_c0_cap_augmented_rank_exactly_two=True,
             original_mismatch_core_each_sign_cap={'s0':2,'s1':1},
             full_tensor_inertia_under_cap='(11-3*p,7-3*n) where (p,n)=inertia(J)',
             scope='necessary on both remaining low-mismatch tensors; not a rank-three exclusion')
    b=(json.dumps(out,indent=2)+'\n').encode()
    a.out.write_bytes(b);print(sha256(b).hexdigest())


if __name__=='__main__':
    main()
