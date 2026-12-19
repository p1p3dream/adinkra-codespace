#!/usr/bin/env python3
"""Exact exceptional-point gate after a rank-26 paired m=2 hit."""
from fractions import Fraction as F
from pathlib import Path
import argparse
import hashlib
import json

import sympy as S
from sympy.polys.matrices import DomainMatrix

import certify_quartic_pure_spinor_raw_n8_m2_channel_screen as ch
from seal_quartic_pure_spinor_raw_n8_expanded_pencil import modular_nullspace


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--channel-receipt',type=Path,required=True)
    p=ap.parse_args().channel_receipt
    s=json.loads(p.read_text())
    assert s['relaxed_hit']['paired_ranks']==[26,13]
    im,up=ch.load()
    D,A,B=ch.base_rows(im,up)
    D=S.Matrix(D)
    A={k:S.Matrix(v) for k,v in A.items()}
    B={k:S.Matrix(v) for k,v in B.items()}
    checked=next(x for x in s['checked'] if x['channel']==s['relaxed_hit']['channel'])
    V={g:S.Matrix([list(map(S.Rational,v)) for v in rows])
       for g,rows in ((3,checked['field_products']),(4,s['relaxed_hit']['closure_products']))}
    H=D.row_join(A[3]).row_join(B[3])
    r,n=ch.kernel(H.T.tolist())
    assert r==25
    ell=next(S.Matrix([v]) for v in n if S.Matrix([v])*V[3]!=S.zeros(1,2))
    assert ell*H==S.zeros(1,H.cols)
    a,b=(ell*V[3]).tolist()[0]
    assert a or b
    t=S.Symbol('t')
    old=t*A[4]+B[4]
    new=t*V[4][:,0]+V[4][:,1]
    full=old.row_join(new)
    # Over Q(t), check the maximum possible rank of the old closure
    # block rather than inferring it from favourable numeric samples.
    generic_old=DomainMatrix.from_Matrix(old).to_field().rank()
    generic_full=DomainMatrix.from_Matrix(full).to_field().rank()
    assert generic_old==10 and generic_full==11
    seed=full.subs(t,1)
    cols=list(seed.rref()[1])
    rows=list(seed[:,cols].T.rref()[1])
    assert len(rows)==len(cols)==generic_full
    M=full[rows,cols]
    # Degree at most 11; twelve exact evaluations determine the minor.
    det=S.Poly(S.interpolate([(k,M.subs(t,k).det()) for k in range(len(cols)+1)],t),t,domain=S.QQ)
    assert det.eval(17)==M.subs(t,17).det()
    primitive=det.clear_denoms()[1].primitive()[1]
    assert not primitive.is_zero
    factors=S.factor_list(primitive)[1]
    branches=[]
    for f,k in factors:
        fv=S.Poly(a*t+b,t,domain=S.QQ).rem(f)
        if fv.is_zero:
            branches.append(dict(factor=str(f.as_expr()),multiplicity=k,detector_zero=True,
                                 common_input_exists=False))
            continue
        rank_old,_=modular_nullspace(old,f,t)
        rank_full,vecs=modular_nullspace(full,f,t)
        assert rank_full in (rank_old,rank_old+1)
        witness=next((v for v in vecs if v[-1]!='0'),None)
        assert bool(witness)==(rank_old==rank_full)
        output=None
        if witness:
            z=S.Matrix(list(map(S.sympify,witness)))
            L=(t*A[3]+B[3]).row_join(t*V[3][:,0]+V[3][:,1])
            output=[str(S.Poly(x,t,domain=S.QQ).rem(f).as_expr()) for x in L*z]
            assert not S.Poly((ell*S.Matrix(list(map(S.sympify,output))))[0],t,domain=S.QQ).rem(f).is_zero
        branches.append(dict(factor=str(f.as_expr()),multiplicity=k,detector_zero=False,
                             closure_ranks=[rank_old,rank_full],common_input_exists=bool(witness),
                             number_of_real_roots=int(f.count_roots(-S.oo,S.oo)),
                             operator_coefficients=witness,field_coordinates=output))
    end=A[4].row_join(V[4][:,0])
    ir1,ir2=ch.j.rank(A[4].tolist()),ch.j.rank(end.tolist())
    inf_witness=None
    if a and ir1==ir2:
        inf_witness=ch.select_nonexact(D.tolist(),A[3].row_join(V[3][:,0]).tolist(),end.tolist())
        assert inf_witness
    print(json.dumps(dict(schema='raw-n8-two-m2-complete-common-input-screen-v1',
         channel_receipt_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),
         gamma_channel=s['relaxed_hit']['channel'],
         detector_coefficients=list(map(str,ell)),
         detector_evaluation=[str(a),str(b)],
         generic_closure_ranks=[generic_old,generic_full],
         necessary_minor_row_indices=rows,necessary_minor_column_indices=cols,
         necessary_minor_primitive=str(S.factor(primitive.as_expr())),
         finite_branches=branches,infinity=dict(detector_zero=not a,
         closure_ranks=[ir1,ir2],common_input_exists=bool(inf_witness),witness=inf_witness)),
         separators=(',',':')))


if __name__=='__main__':main()
