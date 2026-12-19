"""Exact trace-free rank-four lift decision for regular Gaussian-rational slice pencils."""
import argparse
import json
from hashlib import sha256
from pathlib import Path

import sympy as s
from sympy.matrices.normalforms import invariant_factors
from p05_doublet_carrier_spin4_returns import read

t=s.Symbol('t')


def factors(A):
    f=invariant_factors(t*s.eye(4)-A,domain=s.QQ_I.poly_ring(t))
    return [s.Poly(p,t,domain=s.QQ_I).monic().as_expr() for p in f]


def inspect(X0,X1):
    assert X0.shape==X1.shape==(4,4)
    f=s.Poly((t*X0+X1).det(method='domain-ge'),t,domain=s.QQ_I)
    coeff=s.Matrix([f.nth(4-j) for j in range(5)])
    dual=s.Matrix([(-1)**j*s.conjugate(coeff[4-j]) for j in range(5)])
    antipodal=coeff.row_join(dual).rank()<=1
    span=X0.col_join(X1).rank()
    result=dict(slice_stack_rank=span,min_each_chiral_inertia=(span+1)//2,
                quartic_coefficients=list(map(str,coeff)),antipodal_quartic=antipodal)
    chart=next((k for k in range(9) if (X0+k*X1).det() and (X1-k*X0).det()),None)
    if chart is None:
        assert f.is_zero
        return dict(result,regular=False,trace_lift='not decided')
    A=(X1-chart*X0)*(X0+chart*X1).inv()
    F=factors(A);H=factors(-A.H.inv())
    ok=F==H
    assert not ok or antipodal
    return dict(result,regular=True,rotation_parameter=chart,
                invariant_factors=list(map(str,F)),partner_invariant_factors=list(map(str,H)),
                trace_lift=ok,allowed_inertia=([2,2] if ok else []))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--slices',type=Path,help='JSON pair of 4x4 arrays, exact entries in Q(i), already in spectator order')
    args=ap.parse_args()
    src,h=read('p05_doublet_carrier_rank3_exterior_chiral-20261202.json',
               '28a0480a8cd9cdf9dd72faf94a9d3c40c32d487c28df19e36c885598fb75cfd8')
    data,mh=read('p05_doublet_carrier_rank3_exterior_chiral_matrix-20261202.json',src['matrix_sha256'])
    assert [d['spectator_slices_on_bottom_eight'] for d in data]==[[[0,1,2,3],[4,5,6,7]],[[0,1,4,5],[2,3,6,7]]]
    J=s.Matrix([[1,1],[0,1]])
    G=s.zeros(2).row_join(s.eye(2)).col_join(s.eye(2).row_join(s.zeros(2)))
    good=s.diag(J,-J.H.inv());bad=s.diag(J,-s.eye(2))
    U=s.diag(1,1,0,0);V=s.eye(4)-U
    assert G+good.H*G*good==s.zeros(4) and U.H*G*U+V.H*G*V==s.zeros(4)
    # A nonzero *singular* trace metric makes the 16-real determinant vanish even on the failing control.
    B=s.zeros(4);B[1,2]=B[2,1]=1
    assert B+bad.H*B*bad==s.zeros(4) and B.rank()==2
    cases=dict(jordan_pass=inspect(s.eye(4),good),jordan_mismatch=inspect(s.eye(4),bad),
               both_original_slices_singular=inspect(U,V))
    assert cases['jordan_pass']['trace_lift'] and cases['both_original_slices_singular']['trace_lift']
    assert cases['jordan_mismatch']['antipodal_quartic'] and not cases['jordan_mismatch']['trace_lift']
    record=dict(source_sha256=h,source_matrix_sha256=mh,controls=cases,
                scope='Complete trace-free rank-four lift gate for regular slice pencil only, not a tensor feasibility test. Stacked-slice inertia bound and homogeneous quartic proportionality are necessary without regularity.')
    if args.slices:
        u,v=json.loads(args.slices.read_bytes());record['input_result']=inspect(s.Matrix(u),s.Matrix(v))
    blob=(json.dumps(record,indent=2)+'\n').encode()
    args.out.write_bytes(blob);print(sha256(blob).hexdigest())

if __name__=='__main__':
    main()
