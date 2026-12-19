#!/usr/bin/env python3
"""Exact null-trace control for the full-column-rank Perazzo theorem."""

import argparse
from itertools import combinations, permutations, product
import json
from pathlib import Path

import numpy as np

from seal_corrected_line_generic_cubic_origin import CUBIC, N, P, SIG, coo, cols, form_maps, metric, sha
from seal_frozen_grade15_first_normal_tile import det_mod


def read(p):
    return json.loads(p.read_bytes())


def write(p,j):
    p.write_text(json.dumps(j,indent=2,sort_keys=True)+'\n')


def example():
    C=np.zeros((N,N,N),dtype=np.int64)
    for a,b,c,v in ((0,6,6,1),(1,7,7,1),(2,6,8,1),(3,6,9,1),(4,6,10,1),
                    (5,9,9,1),(5,10,10,-1),(6,7,8,2)):
        for k in set(permutations((a,b,c))):C[k]=v
    return C


def check(C):
    assert C.shape==(11,11,11)
    assert all(np.array_equal(C,C.transpose(o)) for o in permutations(range(3)))
    assert not C[:6,:6,:].any()
    J=C[:6,6:,6:].sum(axis=2)
    assert det_mod(J[:5],257)==1
    trace=np.einsum('kii,i->k',C,SIG)
    assert list(trace)==[1,1]+[0]*9
    assert int(trace@(SIG*trace))==0
    return J,trace


def stage(fixture,out):
    out.mkdir(parents=True,exist_ok=True)
    C=example()
    J,t=check(C)
    gamma=read(fixture)['gamma_columns']
    # Verify literal Clifford multiplication in the frame used to compile
    # the symmetric metric equation; no cone specialization is made.
    for a,b,s in product(range(N),range(N),range(32)):
        r1,z1=gamma[a][gamma[b][s][0]]
        r2,z2=gamma[b][gamma[a][s][0]]
        assert r1==r2
        n=z1*gamma[b][s][1]+z2*gamma[a][s][1]
        assert n==(2*int(SIG[a]) if a==b else 0)
    _,_,G=form_maps(C,t)
    shapes={}
    mats={'catalecticant':(N,cols(C.reshape(N,-1))),
          'uncurled_metric':(11*66*32,metric(C,gamma)),
          'flux':(330,cols(G))}
    for k,(n,a) in mats.items():shapes[k]=coo(out/(k+'.coo'),a,n)
    write(out/'manifest.json',dict(schema='11d-perazzo-cubic-rank-control-v1',prime=P,
        gamma_fixture_sha256=sha(fixture),cubic=[int(C[k]) for k in CUBIC],
        s_indices=list(range(6)),t_indices=list(range(6,11)),trace=list(map(int,t)),
        cross_block_at_ones=J.tolist(),cross_block_selected_minor_mod_257=1,
        cross_block_rank=5,always_singular_hessian_nullity_lower_bound=1,
        independent_gradient_pairs_checked=352,shapes=shapes))
    print(shapes,flush=True)


def seal(fixture,previous,manifest,gpu,out):
    x,y,z=map(read,(manifest,gpu,previous))
    C=example()
    J,t=check(C)
    assert x['cubic']==[int(C[k]) for k in CUBIC] and x['cross_block_at_ones']==J.tolist()
    assert x['gamma_fixture_sha256']==sha(fixture) and x['trace']==list(map(int,t))
    assert y['manifest_sha256']==sha(manifest) and x['prime']==P
    assert z['corrected_family']['top_3form_constant_coefficient_image_rank']==165
    for k,want in {'catalecticant':11,'uncurled_metric':7392,'flux':120}.items():
        a,b=x['shapes'][k],y['results'][k]
        assert [b['rows'],b['columns'],b['input_sha256']]==[a['rows'],a['columns'],a['sha256']]
        assert b['rank']==want and b['prime']==P
    assert x['shapes']['uncurled_metric']['columns']-x['independent_gradient_pairs_checked']==7392
    write(out,dict(schema='11d-perazzo-cubic-no-Rarita-family-control-v1',
                scope='All split cubics with full cross-block column rank and full catalecticant; this receipt is one literal null-trace control.',
                exact_fixture_curvature_ranks={'metric':0,'four_form':120,'Rarita':0},
                exact_fixture_uncurled_metric_rank=7392,
                input_sha256={k:sha(v) for k,v in dict(clifford=fixture,previous=previous,stage=manifest,gpu=gpu).items()}))


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    sub=a.add_subparsers(dest='mode',required=True)
    b=sub.add_parser('stage')
    for k in ('fixture','out'):b.add_argument(k,type=Path)
    c=sub.add_parser('seal')
    for k in ('fixture','previous','manifest','gpu','out'):c.add_argument(k,type=Path)
    x=vars(a.parse_args())
    (stage if x.pop('mode')=='stage' else seal)(**x)
