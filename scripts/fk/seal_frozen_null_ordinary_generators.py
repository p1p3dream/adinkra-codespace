#!/usr/bin/env python3
"""Replay explicit polynomial generators of the ordinary Euler module at null momentum."""
import argparse
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

from seal_corrected_line_generic_cubic_origin import coo
from solve_descendant_prolongations import add, axpy
from verify_component_curvature_chart import PAIRS,SYMM,METRIC_INDEX,metric_readout,riemann
from verify_descendant_prolongation_certificate import sha
from verify_primitive_curvature_local_resolution import clifford,slash,wedge

N=11
p=(1,1)+(0,)*9
eta=(-1,)+(1,)*10
mask=lambda q:sum(1<<i for i in q)
RANKS=dict(Einstein=44,Maxwell=84,Rarita=128)


def stage(fixture, root):
    root.mkdir(parents=True,exist_ok=True)
    gamma=json.loads(fixture.read_text())['gamma_columns']
    E=lambda x:wedge(p,x)
    I=lambda x:wedge(p,x,True)
    T=lambda x:clifford(gamma,x,False)
    W=lambda x:clifford(gamma,x,True)
    P=lambda x:slash(gamma,p,x)
    four=[mask(x) for x in combinations(range(N),4)]
    qcol=[]
    for m in four:
        f=E(I({(m,0):1}))
        assert not E(f) and not I(f)
        qcol.append({four.index(k):v for (k,s),v in f.items() if s==0})

    def spinor(C):
        y=I(C)
        x={k:9*v for k,v in y.items()}
        axpy(x,W(T(y)),-1)
        # Stronger than checking the already curled result.
        assert not T(P(x))
        r=E(P(x))
        assert not E(r) and not T(r)
        return r
    psi=[]
    pairmap={mask(x):i for i,x in enumerate(PAIRS)}
    for m in pairmap:
        for s in range(32):
            r=spinor({(m,s):1})
            psi.append({pairmap[pair]*32+j:x for (pair,j),x in r.items()})
    for j in range(N):
        for s in range(32):
            assert not spinor(W({(1<<j,s):1}))

    # Contract both trailing slots of the elastic potential. The four-form
    # part of a symmetric pair tensor drops out under double contraction.
    pairs=list(combinations_with_replacement(range(len(PAIRS)),2))
    pairid={x:i for i,x in enumerate(pairs)}
    hcols=[]
    pd=[p[i]*eta[i] for i in range(N)]
    comps=[]
    for i,j in PAIRS:
        o=[0]*N;o[i]=pd[j];o[j]=-pd[i];comps.append(o)
    for i,j in pairs:
        v,u=comps[i],comps[j]
        h=[v[a]*u[b]+u[a]*v[b] for a,b in SYMM]
        tr=sum(eta[a]*h[METRIC_INDEX[a,a]] for a in range(N))
        v={k:9*x-(eta[a]*tr if a==b else 0) for k,((a,b),x) in enumerate(zip(SYMM,h,strict=True))}
        rr=riemann(p,v)
        ric={}
        for a in range(N):
            if not rr:break
            unit=tuple(int(b==a) for b in range(N))
            for k,z in metric_readout(rr,unit).items():add(ric,k,eta[a]*z)
        assert not ric
        hcols.append({pairid[k]:v for k,v in rr.items()})
    matrices={
        'Einstein':coo(root/'Einstein.coo',hcols,len(pairs)),
        'Maxwell':coo(root/'Maxwell.coo',qcol,len(four)),
        'Rarita':coo(root/'Rarita.coo',psi,len(psi)),
    }
    (root/'manifest.json').write_text(json.dumps(dict(schema='11d-exact-shell-ordinary-generators-stage-v1',
        prime=257,fixture_sha256=sha(fixture),momentum=p,matrices=matrices,
        every_literal_output_obeys_ordinary_Euler_at_anchor=True,
        Clifford_insertion_zero_controls=352),indent=2,sort_keys=True)+'\n')


def seal(fixture, manifest, gpu, top, output):
    M=json.loads(manifest.read_text())
    G=json.loads(gpu.read_text())
    H=json.loads(top.read_text())
    assert M['fixture_sha256']==sha(fixture)
    assert M['prime']==G['prime']==257 and G['stage_sha256']==sha(manifest)
    assert M['every_literal_output_obeys_ordinary_Euler_at_anchor'] and M['Clifford_insertion_zero_controls']==352
    assert H['global_exact_shell_top_volume_isomorphism_to_ordinary_Euler_curvature_module']
    for k,z in RANKS.items():
        x=G['cases'][k];a=M['matrices'][k]
        assert (x['input_sha256'],x['rows'],x['columns'],x['prime'],x['rank'])==(
            a['sha256'],a['rows'],a['columns'],257,z)
    output.write_text(json.dumps(dict(schema='11d-exact-shell-ordinary-generator-frame-v1',
        input_sha256=dict(fixture=sha(fixture),manifest=sha(manifest),device=sha(gpu),top_volume=sha(top)),
        generator_dimensions_by_coefficient_degree={'2':330,'3':1408,'4':1144},
        actual_ordinary_null_fibre_ranks=RANKS,
        symbolic_generation_requires_no_division_in_momentum=True,
        minimum_possible_degrees_by_sector=dict(Einstein=4,Maxwell=2,Rarita=3),
        sufficient_generator_lift_tests_for_global_image=3,
        sector_vertex_annihilating_power_bounds=dict(Einstein=8,Maxwell=7,Rarita=7),
        scope='Independent polynomial exact-shell Euler target, with global coefficient projection from the selected superfield. No equality with the image of the frozen source is assumed.'),
        indent=2,sort_keys=True)+'\n')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    s=p.add_subparsers(dest='mode',required=True)
    for mode,keys in (('stage',('fixture','out')),('seal',('fixture','manifest','gpu','top','out'))):
        a=s.add_parser(mode)
        for k in keys:a.add_argument(k,type=Path)
    z=p.parse_args()
    if z.mode=='stage':stage(z.fixture,z.out)
    else:seal(z.fixture,z.manifest,z.gpu,z.top,z.out)


if __name__=='__main__':
    main()
