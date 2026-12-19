"""Annihilator certificates for one saturated side with mismatch <=1 on its partner."""
import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sympy as s
from p05_doublet_carrier_rank3_joint_outer_no import OUTER, INNER, OUTER_CHANNEL_ROWS, OUTER_OTHER_ROWS
from p05_doublet_carrier_spin4_complement_extended16 import mf, entries
from p05_doublet_carrier_spin4_returns import read
from p05_six_silent_one_form_exact import dm


def check(left,partner,R,M_other):
    o=[0,1,4,5]
    mid=left.extract(list(range(16)),[2,3])
    assert mid.rank()==M_other.rank()==mid.hstack(M_other).rank()==2
    assert left.extract(INNER,o).is_zero_matrix and partner.extract(INNER,o).is_zero_matrix
    assert R.extract(OUTER_OTHER_ROWS,OUTER).is_zero_matrix
    E=R.extract(OUTER_CHANNEL_ROWS,OUTER)
    assert E.rank()==4
    H=E*left.extract(OUTER,o);B=E*partner.extract(OUTER,o)
    assert B.det()
    Bi=B.inv()
    def constraint(g):
        Z=dm(s.diag(g,g))*Bi
        def stack(A):
            return A.extract([0,1],[0,1]).vstack(A.extract([0,1],[2,3]))
        return stack(Z*H).hstack(stack(Z))
    t=s.Symbol('t'); one=s.Poly(1,t,extension=s.I)
    mats=[constraint(s.Matrix([[1,k]])) for k in range(4)]
    lag=[s.prod((t-k)/s.Integer(i-k) for k in range(4) if i!=k) for i in range(4)]
    cert=[];bez=[];g=None
    for rows in combinations(range(4),3):
        for cols in combinations(range(4),3):
            vals=[m.domain.to_sympy(m.extract(list(rows),list(cols)).det()) for m in mats]
            p=s.Poly(sum(y*v for y,v in zip(vals,lag)),t,extension=s.I)
            if p.is_zero:continue
            if g is None:
                g=p.monic();bez=[one.mul_ground(1/p.LC())]
            else:
                a,b,h=g.gcdex(p)
                if h.degree()==g.degree():continue
                assert a*g+b*p==h
                g=h;bez=[a*x for x in bez]+[b]
            cert.append((rows,cols,p))
            if g==one:break
        if g==one:break
    assert g==one and sum((a*p for a,(_,_,p) in zip(bez,cert)),one*0)==one
    inf=constraint(s.Matrix([[0,1]]))
    assert inf.rank()==4
    return dict(outer_basis=entries(E),B=entries(B),H=entries(H),B_det=str(B.domain.to_sympy(B.det())),
                finite_minors=[dict(rows=r,cols=c,coeffs=list(map(str,p.all_coeffs())),bezout_coeffs=list(map(str,a.all_coeffs()))) for a,(r,c,p) in zip(bez,cert)],
                infinity_augmented_matrix=entries(inf),infinity_det=str(inf.domain.to_sympy(inf.det())))


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',type=Path,required=True)
    args=p.parse_args()
    joint,h=read('p05_doublet_carrier_rank3_joint_outer_no-20261202.json',
                 '9d08538df518caf06ae74e388ea211fc07c4e99e544fe5a81b2aa4cfbe6211cf')
    cross,ch=read('p05_doublet_carrier_rank3_cross_pencil-20261202.json',joint['source_pencil_sha256'])
    data,mh=read('p05_doublet_carrier_rank3_cross_pencil_matrix-20261202.json',cross['matrix_sha256'])
    assert mh==joint['source_pencil_matrix_sha256']
    D=[];R=[]
    for d in data['individual']:
        D.append(mf(16,6,d['mismatch_adjoint_join']))
        R.append(mf(18,16,d['inv_elimination_basis'])*mf(16,16,d['invertible_constant_T0']).inv())
    report=dict(source_certificate=h,cross_sha256=ch,matrix_sha256=mh,
        cases=[check(D[i],D[1-i],R[i],D[1-i].extract(list(range(16)),[2,3])) for i in (0,1)],
        scope='Both orientations of saturated versus rank-zero or rank-one mismatch are impossible for the fixed c=0 rank-three returns. Together with the separate (2,2) obstruction this excludes all saturated sides, not rank three in general.')
    blob=(json.dumps(report,indent=2)+'\n').encode();args.out.write_bytes(blob)
    print(sha256(blob).hexdigest())

if __name__=='__main__':
    main()
