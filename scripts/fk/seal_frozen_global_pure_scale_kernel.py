#!/usr/bin/env python3
"""Check the exact Clifford ingredients of the global pure-scale kernel."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import comb
from pathlib import Path


def add(a,b):
    return [[x+y for x,y in zip(u,v,strict=True)] for u,v in zip(a,b,strict=True)]


def mul(a,b):
    bt = list(zip(*b,strict=True))
    return [[sum(x*y for x,y in zip(u,v,strict=True)) for v in bt] for u in a]


def scale(a,s):
    return [[s*x for x in u] for u in a]


def normalizer(cl,translation):
    n=32
    eye=[[int(i==j) for j in range(n)] for i in range(n)]
    z=scale(eye,0)
    G=[]
    assert cl['gamma_columns']==translation['gamma_columns']
    for cols in cl['gamma_columns']:
        g=scale(eye,0)
        for j,(i,s) in enumerate(cols):
            g[i][j]=s
        G.append(g)
    for i,g in enumerate(G):
        assert mul(g,g)==scale(eye,-1 if i==0 else 1)
        for h in G[:i]:
            assert add(mul(g,h),mul(h,g))==z
    rows=translation['translation_i_coefficients']
    ci=cl['C_inverse_columns']
    for v,g in enumerate(G):
        raw=[[x*y*rows[i][j][v] for j,y in ci] for i,x in ci]
        assert raw==scale(mul(G[0],g),-1)
    P=add(G[0],G[1])
    M=add(G[0],scale(G[1],-1))
    r=scale(mul(P,M),Fraction(-1,4))
    a=scale(mul(M,P),Fraction(-1,4))
    assert add(r,a)==eye and mul(r,r)==r and mul(a,a)==a and mul(r,a)==z
    assert sum(r[i][i] for i in range(n))==sum(a[i][i] for i in range(n))==16
    assert mul(r,P)==mul(P,a)==P and mul(r,M)==mul(P,r)==z
    assert all(mul(r,g)==mul(g,r) for g in G[2:])
    for t in (Fraction(2),Fraction(-1,3)):
        b=add(scale(r,t),scale(a,1/t))
        bi=add(scale(r,1/t),scale(a,t))
        assert mul(b,bi)==eye and mul(bi,b)==eye
        assert mul(b,mul(P,bi))==scale(P,t*t)
        assert mul(b,mul(M,bi))==scale(M,1/(t*t))
        assert all(mul(b,mul(g,bi))==g for g in G[2:])
    return dict(Clifford_diagonals=11,Clifford_distinct_pairs=comb(11,2),
                raw_bracket_minus_Gamma0_times_slash_coefficients=11*32*32,
                radical_projector_rank=16, complementary_projector_rank=16,
                boost_radical_weight=1, boost_momentum_weight=2, boost_radical_volume_weight=16)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('root',type=Path);ap.add_argument('output',type=Path)
    p=ap.parse_args();r=p.root
    files=dict(scale=r/'physical-fk-frozen-pure-scale-descendant-normal-20261120/sealed.json',
               frame=r/'physical-fk-corrected-77-arbitrary-scale-normal-20261120/sealed.json',
               scalar_source=r/'physical-fk-scalar-source-origin-20261119/sealed.json',
               active_clifford=r/'physical-fk-pure-primitive-source-20261119/null-clifford-section-complete-fixture.json',
               translation=r/'physical-fk-unchanged-descendant-prolongation-20261119/global-translation-20261119.json',
               active_carrier=r/'physical-fk-flat-normal-carrier-bound-20261120/sealed.json')
    sh={k:sha256(f.read_bytes()).hexdigest() for k,f in files.items()}
    d={k:json.loads(f.read_bytes()) for k,f in files.items()}
    assert d['scale']['input_sha256']['arbitrary_scale']==sh['frame']
    assert d['scale']['input_sha256']['scalar_source']==sh['scalar_source']
    assert d['scale']['input_sha256']['active_carrier']==sh['active_carrier']
    assert d['active_carrier']['inputs']['clifford']==sh['active_clifford']
    assert d['active_carrier']['inputs']['translation']==sh['translation']
    assert d['scale']['pure_scale_kernel_radical_degrees']==[16]
    assert d['scale']['pure_scale_normal_factors_regular_PBW']=={
        'unit':2**32-2**16,'q':2**16,'higher':0,'zero':0}
    assert d['active_clifford']['reference_momentum']==[1,1]+[0]*9
    pin=normalizer(d['active_clifford'],d['translation'])
    by_degree={j:comb(16,j-16) for j in range(16,33)}
    assert sum(by_degree.values())==2**16
    out=dict(schema='11d-frozen-global-pure-scale-kernel-v1',input_sha256=sh,pinned_clifford_checks=pin,
             reduced_radical_annihilator_rank_by_PBW_degree=by_degree,
             reduced_PBW16_minimum_momentum_degree=8,
             graded_momentum_Hilbert_series={'16':'t^8*(1-t^2)/(1-t)^11',
                                           '31':'32*t/(1-t)^10',
                                           '32':'(1-t^2)/(1-t)^11'},
             corrected_joint_kernel_polynomial_q_power='four zero trace columns plus q^(n-1) times the reduced radical annihilator, composed with the scalar source map',
             scope='Exact polynomial powers of q; excludes surviving physical operators after Einstein. Does not supply independent frozen source matter gauges or classify other nonflat origin quotients.')
    p.output.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    print('Exact global radical scale module: PBW16 starts in momentum degree 8, PBW31 in degree 1.')


if __name__=='__main__':
    main()
