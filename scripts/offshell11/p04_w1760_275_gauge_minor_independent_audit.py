#!/usr/bin/env python3
"""Independent quotient and actual-null gauge replay for W1760/275."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p04_aux429_projector import H
from p04_hook_gauge_extension_rank import INDEX, old_columns, new54_columns
from p04_new_fermion1408_hook_fixed_rank import COORDS
from p04_hook_stf54_275_curve_independent_audit import source as graph_source
from p04_hook_stf54_275_compensator_independent_audit import symmetric_basis
import p04_w1760_275_low_slice as w

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031'
PRIMARY=BASE/'w1760_275_gauge_minor.json'
OUT=BASE/'w1760_275_gauge_minor_independent_audit.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def reduce_sparse(column,basis,convert=lambda x:x):
    v={INDEX[key]:convert(z) for key,z in column.items() if z}
    for pivot in sorted(basis):
        factor=v.get(pivot,0)
        if not factor:continue
        for row,value in basis[pivot].items():
            new=v.get(row,0)-factor*value
            if new:v[row]=new
            else:v.pop(row,None)
    return v


def insert_sparse(column,basis,convert=lambda x:x):
    v=reduce_sparse(column,basis,convert)
    if not v:return False
    pivot=min(v)
    factor=v[pivot]
    basis[pivot]={row:value/factor for row,value in v.items()}
    return True


def main():
    primary=json.loads(PRIMARY.read_text());assert primary['passed']
    exact={}
    for column in old_columns():insert_sparse(column,exact,Fraction)
    assert len(exact)==55
    for column in new54_columns():insert_sparse(column,exact,Fraction)
    assert len(exact)==109
    T=w.tensor275({0:1},{(1,2):1})
    rows=[]
    for alpha,beta,target in ((0,0,65),(0,1,66)):
        vals=[]
        for kind in (0,1):
            chi=w.source275(T,{0:1},alpha,kind)
            returned=w.return_hook(chi,beta)
            residual=reduce_sparse(returned,exact,Fraction)
            vals.append(residual.get(target,Fraction(0)))
        rows.append(vals)
    det=rows[0][0]*rows[1][1]-rows[0][1]*rows[1][0]
    assert [[str(z) for z in row] for row in rows]==primary['nonnull_two_source_gauge_rows']
    assert det==Fraction(31200)
    null_counts={}
    pnull={0:1,1:1}
    hnull={(0,2):1,(1,2):-1}
    Tnull=w.tensor275(pnull,hnull)
    for sign in (1,-1):
        basis={}
        for epsilon in range(32):
            for beta in range(32):
                col={key:H(*key,0,epsilon).get(beta,0)+sign*H(*key,1,epsilon).get(beta,0)
                     for key in COORDS}
                insert_sparse(col,basis,Fraction)
        old_rank=len(basis)
        assert old_rank==55
        for name,entries in symmetric_basis(1):
            insert_sparse(graph_source(pnull,entries),basis,Fraction)
        graph_rank=len(basis)
        assert graph_rank==primary['actual_null_branch_checks'][str(sign)]['joint_hook_gauge_rank']
        nonzero=0
        raw_terms=0
        for alpha in range(32):
            chi=w.source275(Tnull,pnull,alpha,1)
            for beta in range(32):
                returned=w.return_hook(chi,beta)
                raw_terms+=len(returned)
                nonzero+=bool(reduce_sparse(returned,basis,Fraction))
        assert nonzero==0 and raw_terms==576
        null_counts[str(sign)]={'old_rank':old_rank,'joint_graph_rank':graph_rank,
                                'return_outside_graph_charge_pairs':nonzero,
                                'raw_return_terms':raw_terms}
    receipt={'schema':'p04-w1760-275-gauge-minor-independent-audit-v1','passed':True,
             'primary_sha256':sha(PRIMARY),
             'nonnull_exact_two_source_rows':[[str(z) for z in row] for row in rows],
             'nonnull_exact_determinant':str(det),
             'actual_null_basis_from_direct_54_parameter_family':null_counts,
             'scope':'Independent Fraction echelon reconstruction of the e0 old+STF54 gauge quotient and nonzero W1760 2×2 minor, plus both actual-null sign branches using a different explicit 54-parameter transverse basis rather than producer RREF. All1024 charge-pair returns lie in the actual null graph. This is bounded one-copy W1760 source/return arithmetic; full auxiliary closure, changed laws and extra copies remain open.',
             'input_sha256':{str(PRIMARY.relative_to(ROOT)):sha(PRIMARY)}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),det,null_counts)


if __name__=='__main__':main()
