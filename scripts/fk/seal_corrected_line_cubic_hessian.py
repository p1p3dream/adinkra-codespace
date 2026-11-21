#!/usr/bin/env python3
"""Seal deliberately singular-Hessian cubic trace controls for the corrected line."""
import argparse
from itertools import permutations
import json
from pathlib import Path

import numpy as np

from seal_corrected_line_generic_cubic_origin import CUBIC, SIG, coo, cols, metric, sha


def fixtures():
    def make(a, rows):
        C=np.zeros((11,11,11),dtype=np.int64)
        for x, choices in enumerate(rows):
            for j,k,m in choices:
                for ijk in set(permutations((x,a+j,a+k))):
                    C[ijk]=m
        return C
    first=make(7,[[(0,0,1)],[(1,1,1)],[(0,1,1)],[(0,2,1)],[(0,3,1)],[(1,2,1)],[(1,3,1)]])
    second=make(8,[[(0,0,1)],[(1,1,1)],[(2,2,1),(1,1,-1)],[(0,1,1)],[(0,2,1)],[(1,2,1)],[],[]])
    second[6,6,6]=second[7,7,7]=2
    for c in set(permutations((0,8,8))):
        second[c]=3
    return dict(perazzo_7_4=(first,7,4),perazzo_8_3_plus_peripheral=(second,6,3))


def make_stage(fixture, out):
    out.mkdir(parents=True, exist_ok=True)
    gamma=json.loads(fixture.read_text())['gamma_columns']
    data={}
    for name,(C,nleft,nright) in fixtures().items():
        t=np.einsum('kii,i->k',C,SIG)
        assert any(t) and t@(SIG*t)==0
        A=metric(C,gamma)
        F=C.reshape(11,-1)
        data[name]={'trace':list(map(int,t)), 'cubic':[int(C[k]) for k in CUBIC],
                    'uncurled_metric':coo(out/(name+'-metric.coo'),A,11*66*32),
                    'cat':coo(out/(name+'-cat.coo'),cols(F),len(F))}
    (out/'manifest.json').write_text(json.dumps(data,indent=2)+'\n')


def seal(fixture, manifest, gpu, output):
    M=json.loads(manifest.read_text())
    G=json.loads(gpu.read_text())
    assert G['prime']==257 and sha(manifest)==G['stage_sha256']
    cases={}
    for key,(C,a,b) in fixtures().items():
        u=M[key]
        t=np.einsum('kii,i->k',C,SIG)
        assert any(t) and t@(SIG*t)==0 and list(t)==u['trace']
        assert [int(C[k]) for k in CUBIC]==u['cubic']
        # C(x) sends the a distinguished coordinate vectors into only b
        # rows for every x. This certifies identically zero determinant,
        # not a value test or a certificate based on random substitutions.
        assert a>b
        assert not np.any(C[:11-b,:a,:])
        for test,rank in (('cat',11),('uncurled_metric',7392)):
            x=G['cases'][key][test]
            assert (x['input_sha256'],x['rows'],x['columns'],x['rank'],x['prime'])==(
                u[test]['sha256'],u[test]['rows'],u[test]['columns'],rank,257)
        cases[key]=dict(catalecticant_rank=11,metric_rank=7392,trace=u['trace'],
                        hessian_nullity_lower_bound=a-b,
                        hessian_determinant_identically_zero=True)
    data=dict(schema='11d-corrected-line-cubic-singular-hessian-controls-v1',
              scope='Two exact null-trace controls. Every metric kernel has the 352 literal gradient pairs, independently replayed over integers when the operands are produced.',
              input_sha256={p.name:sha(p) for p in (fixture,manifest,gpu)},cases=cases)
    output.write_text(json.dumps(data,sort_keys=True,indent=2)+'\n')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    s=p.add_subparsers(dest='mode',required=True)
    st=s.add_parser('stage')
    z=s.add_parser('seal')
    for k in ('fixture','out'):
        st.add_argument(k,type=Path)
    for k in ('fixture','manifest','gpu','out'):
        z.add_argument(k,type=Path)
    a=p.parse_args()
    if a.mode=='stage':
        make_stage(a.fixture,a.out)
    else:
        seal(a.fixture,a.manifest,a.gpu,a.out)


if __name__=='__main__':
    main()
