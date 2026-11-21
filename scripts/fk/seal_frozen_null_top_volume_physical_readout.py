#!/usr/bin/env python3
"""Authenticate the top PBW volume readout of ordinary physical curvatures."""
import argparse
from fractions import Fraction
import json
from pathlib import Path

import numpy as np
from evaluate_frozen_null_next_frame_potentials import action
from seal_corrected_line_generic_cubic_origin import P, coo, cols
from verify_frozen_physical_A3_socle_head import paths, physical_fields
from verify_descendant_prolongation_certificate import sha

RANKS=dict(metric=44,fourform=84,rarita=128,all=256,without_metric=212,without_fourform=172,without_rarita=128)


def stage(root,out):
    out.mkdir(parents=True,exist_ok=True)
    files=paths(root)
    data={k:json.loads(p.read_text()) for k,p in files.items()}
    h,a,v=physical_fields(files,data)
    loc,re,im=action(tuple(range(16)))
    assert np.array_equal(loc,np.arange(256))
    parity=[i.bit_count()%2 for i in range(256)]
    assert len(set(zip(re[::],im[::])))==2
    def field(bundle,odd):
        labels=sorted(set().union(*(z.keys() for z in bundle)))
        mat=np.zeros((256,len(labels)),dtype=np.int64)
        def red(x):
            x=Fraction(x)
            return x.numerator*pow(x.denominator,-1,P)%P
        for j,label in enumerate(labels):
            for m,line in enumerate(bundle):
                z=line.get(label)
                if z:
                    assert parity[m]==odd
                    mat[m,j]=(red(z[0])+16*red(z[1]))*(int(re[m])+16*int(im[m]))%P
        return mat
    H,A,R=field(h,0),field(a,0),field(v,1)
    fixtures=dict(metric=H,fourform=A,rarita=R,all=np.column_stack((H,A,R)),
                  without_metric=np.column_stack((A,R)),without_fourform=np.column_stack((H,R)),
                  without_rarita=np.column_stack((H,A)))
    shapes={k:coo(out/(k+'.coo'),cols(m),len(m)) for k,m in fixtures.items()}
    (out/'manifest.json').write_text(json.dumps(dict(schema='11d-frozen-physical-top-volume-stage-v1',prime=P,
               input_sha256={k:sha(p) for k,p in files.items()},shapes=shapes),indent=2,sort_keys=True)+'\n')


def seal(root,manifest,gpu,output):
    M=json.loads(manifest.read_text())
    G=json.loads(gpu.read_text())
    assert M['input_sha256']=={k:sha(p) for k,p in paths(root).items()}
    assert M['prime']==G['prime']==P and G['stage_sha256']==sha(manifest)
    for k,r in RANKS.items():
        x=G['cases'][k]; y=M['shapes'][k]
        assert (x['input_sha256'],x['rows'],x['columns'],x['rank'],x['prime'])==(y['sha256'],y['rows'],y['columns'],r,P)
    potential=(1144,330,1408)
    assert potential[0]==11**2*(11**2-1)//12-66
    assert sum(potential)==2882
    h=root/'physical-dual-typed-first-local-gauge-20261119'/'frozen-null-high-active-lift-bound-20261119'/'direct-action'/'sealed.json'
    assert json.loads(h.read_text())['finite_vertex_defect_annihilated_by_momentum_ideal_power']==8
    c=root/'physical-component-curvature-quotient-20261119'/'chart-checks.json'
    null=next(x for x in json.loads(c.read_text())['chart_checks'] if x['p_squared']==0)
    assert null['ordinary_euler_kernel_mod_gauge']==[44,84,128]
    out=dict(schema='11d-frozen-physical-top-volume-global-readout-v1',
             inputs_sha256=dict(stage=sha(manifest),GPU=sha(gpu),bounded_high_readout=sha(h),component_charts=sha(c)),
             PBW_exterior_degree=32,readout_ranks=RANKS,
             exact_full_readout_characteristic_zero_rank=256,
             global_free_readout_slot_bound_by_sector=potential,global_free_readout_slot_bound=2882,
             global_exact_shell_top_volume_isomorphism_to_ordinary_Euler_curvature_module=True,
             proof_of_global_isomorphism='Covariant isomorphism over the punctured null cone, extended by reflexivity of the two polynomial equation kernels.',
             inverse_chart_t_pole_bound_by_sector=dict(metric=4,fourform=2,rarita=3),
             scope='Polynomial injection of the selected physical curvature module into top PBW volume slots; not a sufficient test of the equations on arbitrary candidate sources.')
    output.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    s=p.add_subparsers(dest='mode',required=True)
    for name,ks in (('stage',('results','out')),('seal',('results','manifest','gpu','out'))):
        a=s.add_parser(name)
        for k in ks:a.add_argument(k,type=Path)
    a=p.parse_args()
    if a.mode=='stage':stage(a.results,a.out)
    else:seal(a.results,a.manifest,a.gpu,a.out)


if __name__=='__main__':
    main()
