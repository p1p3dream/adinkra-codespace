#!/usr/bin/env python3
"""Independent endpoint compatibility for two fixed-pair hook spans."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031'
PRIMARY=BASE/'hook_gauge_extension_span.json'
OUT=BASE/'hook_stf54_span_endpoint_independent_audit.json'


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def rank(rows):
    a=[[Fraction(x) for x in row] for row in rows]
    r=0
    for c in range(len(a[0])):
        pivot=next((i for i in range(r,len(a)) if a[i][c]),None)
        if pivot is None:continue
        a[r],a[pivot]=a[pivot],a[r]
        z=a[r][c]
        a[r][c:]=[x/z for x in a[r][c:]]
        for i in range(r+1,len(a)):
            z=a[i][c]
            if z:a[i][c:]=[x-z*y for x,y in zip(a[i][c:],a[r][c:])]
        r+=1
        if r==len(a):break
    return r


def main():
    primary=json.loads(PRIMARY.read_text())
    assert primary['passed']
    results={}
    for key,expected_rank in (('stf54_extension',4),('spatial_hook320_extension',3)):
        entry=primary[key]
        witnesses=[[Fraction(x) for x in item[2]] for item in entry['witnesses']]
        basis=[[Fraction(x) for x in row] for row in entry['kernel']]
        assert len(witnesses)==expected_rank and rank(witnesses)==expected_rank
        assert all(sum(x*y for x,y in zip(row,v))==0 for row in witnesses for v in basis)
        assert len(basis)==5-expected_rank
        endpoints=[(v[0],v[4]) for v in basis]
        if key=='stf54_extension':
            assert endpoints==[(Fraction(-8,1377),Fraction(1))]
            compatible=False
        else:
            assert endpoints==[(Fraction(-80,243),Fraction(0)),(Fraction(0),Fraction(1))]
            compatible=True
        assert compatible==entry['fixed_old_coefficient_one_and_negative_identity_one_compatible']
        results[key]={'witness_rank':expected_rank,
                      'exact_kernel_dimension':len(basis),
                      'kernel_endpoints':[[str(x),str(y)] for x,y in endpoints],
                      'fixed_endpoint_pair_1_1_compatible':compatible}
        if compatible:
            fixed=[Fraction(-243,80)*x+y for x,y in zip(*basis)]
            assert (fixed[0],fixed[4])==(1,1)
            assert all(sum(x*y for x,y in zip(row,fixed))==0 for row in witnesses)
            results[key]['fixed_endpoint_solution']=[str(x) for x in fixed]
    receipt={'schema':'p04-hook-stf54-span-endpoint-independent-audit-v1','passed':True,
             'primary_sha256':sha(PRIMARY),'results':results,
             'scope':'Independent Fraction rank and kernel replay on compact full-row witness minors. STF54 rank4 has unique endpoint ratio -8/1377:1 and cannot satisfy frozen-old=negative-identity=1; spatial-hook320 rank3 has two endpoint directions and can. Full605 relation checks and gauge basis are producer-bound, not reassembled here. This does not settle full A-A or Q closure.',
             'input_sha256':{str(PRIMARY.relative_to(ROOT)):sha(PRIMARY)}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),results)


if __name__=='__main__':main()
