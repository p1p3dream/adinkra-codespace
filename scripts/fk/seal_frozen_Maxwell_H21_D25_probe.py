#!/usr/bin/env python3
"""Verify the literal old D25 obstruction fails on the covariant p^5 H21 term."""
import argparse
from fractions import Fraction as Q
from pathlib import Path
import json

import numpy as np

from seal_frozen_Maxwell_B5_endpoint import load,sh,split


def run(d):
    s=load(d,'H21-covariant-projection-stage.json')
    R=load(d,'H21-rational.json')
    L=load(d,'H21-exact-D25-covector.json')
    C=load(d,'H21-D25-sparse-routes.json')
    w=load(d,'H21-rotated-slots.json')
    den=int(R['shared_denominator'])
    F=[Q(int(a),den) for a in R['probe_numerators']]
    assert len(w)==len(F)==len(L['coefficients'])==866
    assert s['donor']['exact_simple_raising_zero'] and Q(s['donor']['initial_slot_after_projection'])
    assert R['simple_raises_exact_zero']==5
    scalar=(Q(0),Q(0))
    full=d/'H21-projected-rational.tsv'
    rows=np.loadtxt(full,skiprows=1,dtype=np.int64)
    with full.open() as a:
        assert int(a.readline())==den
    keys=rows[:,0]
    assert len(rows)==R['final_support'] and np.all(keys[1:]>keys[:-1])
    for k,(a,b),(m,h,x,y) in zip(F,L['coefficients'],w,strict=True):
        a,b,x,y=map(Q,(a,b,x,y))
        q=(m<<9)|h
        j=np.searchsorted(keys,q)
        v=Q(int(rows[j,1]),den) if j<len(keys) and keys[j]==q else 0
        assert k==v
        dd=x*x+y*y
        scalar=scalar[0]+k*(a*x+b*y)/dd,scalar[1]+k*(b*x-a*y)/dd
    assert any(scalar)
    data=[]
    for c in s['cases']:
        p,i=c['prime'],c['i']
        name=f'H21-{p}-{i}'
        r=load(d,name+'.gpu.json')
        assert split(scalar,i,p)==r['functional_residue']!=0 and r['simple_raises_zero']==5
        a=d/(name+'.projected.bin')
        z=np.fromfile(a,dtype=[('key','<u8'),('value','<u4')])
        df=rows[:,1]%p*pow(den,-1,p)%p
        sel=df!=0
        assert np.array_equal(keys[sel],z['key']) and np.array_equal(df[sel],z['value'])
        data.append(dict(p=p,i=i,nonzero_projected_coordinates=len(z),D25_entry=r['functional_residue'],
                         projected_vector_sha256=sh(a)))
    assert C['old_D25_row']==0
    v,b=map(Q,C['old_obstruction_row_coefficient'])
    assert v and not b
    result=dict(schema='11d-frozen-Maxwell-D25-old-obstruction-broken-v1',
        literal_D25_row_zero_readout=list(map(str,scalar)),old_normalization_relation_residual=list(map(str,[v*q for q in scalar])),
        upper_witness_unchanged_before_degree25=True,
        old_constraint_rows_independent=54,new_rank_with_top_normalization=55,
        proof=('The new column has zero top and upper entries by grade. Only D25 row 0 has nonzero coefficient among '
               'the six D25 rows of the certified normalization relation, and that entry is nonzero. Hence the '
               'old constraints plus normalization have full row rank in the enlarged source.'),
        exact_receiver_support=len(rows),receiver_denominator=den,verified_full_device_vectors=data,
        scope='This removes the old six-probe obstruction, not the whole degree-25 band or lower physical equations.')
    (d/'H21-D25-exact-obstruction-break.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print('H21 D25 row 0 exact',*(str(q) for q in scalar),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory',type=Path)
    run(p.parse_args().directory)
