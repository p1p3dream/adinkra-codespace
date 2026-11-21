#!/usr/bin/env python3
"""Turn the pointwise H21 obstruction probe into a one-vector covariant test."""
import argparse
from fractions import Fraction
import json
from pathlib import Path

import numpy as np

from count_frozen_Maxwell_endpoint_covariants import sym
from count_frozen_Maxwell_top_packet import VECTOR,exterior,multiplicity,tensor
from stage_frozen_Maxwell_B5_endpoint import (FICK,POS,RHO,SIM,adjoint_seed,coroot,
    donor_test,fmod,gmod,max_power,rational_slots,root_matrices,rotor,sh,write_rational_plan)


def run(fixture,out):
    assert sh(fixture)==FICK
    grade,degree=21,5
    original=(2,2,2,-8,0); highest=(8,2,2,2,0)
    R=sym(degree)-sym(degree-2)
    mult=multiplicity(tensor(R,exterior(VECTOR,4)),highest)
    assert mult==1
    F,M=root_matrices(json.loads(fixture.read_text()))
    sv,vv=rotor(F)
    D=donor_test(M,vv,degree,highest)
    covfile=out/'H21-D25-covectors.json'
    cov=json.loads(covfile.read_text())
    stage=out/'H21-D25-sparse-routes.npz'
    assert cov['stage_sha256']==sh(stage)
    routes=np.load(stage)
    r=rational_slots(routes['keys'],F,sv,vv,grade,original,highest)
    ell={}
    for c in cov['cases']:
        p,i=c['prime'],c['i_residue']
        ell[p,i]={q:x*pow(gmod(v,p,i),-1,p)%p for (q,v),x in zip(
             r,c['coefficients'],strict=True) if x}
    seed=adjoint_seed(ell[257,241],F,257)
    assert len(seed)>0
    rational=out/'H21-rational.plan'
    rotated=out/'H21-rotated-slots.json'
    write_rational_plan(rational,grade,highest,M,seed,r)
    rotated.write_text(json.dumps(
        [[m,h,str(Fraction(v.real)),str(Fraction(v.imag))] for (m,h),v in r],
        indent=2)+'\n')
    C=[]
    for (p,i),l in ell.items():
        path=out/f'H21-{p}-{i}.plan'
        with path.open('w') as f:
            def put(*v):
                print(*v,file=f)
            put('FK_AST_B5_2',p,len(POS),grade)
            for a,((e,_,h),(g,_,j)) in reversed(list(zip(POS,M,strict=True))):
                cap,shift=max_power(highest,a,min(grade,32-grade)+3),coroot(highest,a)+coroot(RHO,a)
                assert 0<shift and shift+cap<p
                put(cap,shift,int(a in SIM))
                for X in (e,h,g,j):
                    values=[(u,v,fmod(c,p)) for u,w in enumerate(X) for v,c in w.items()]
                    assert all(z for _,_,z in values)
                    put(len(values))
                    for u,v,z in values:put(u,v,z)
            for v in (seed,l):
                put(len(v))
                for (m,h),c in sorted(v.items()):put(m,h,c%p)
        C.append(dict(prime=p,i=i,functional_terms=len(l),plan=path.name,plan_sha256=sh(path)))
    result=dict(schema='11d-frozen-H21-degree25-obstruction-covariant-projection-v1',
                degree=degree,exterior_grade=grade,source_highest_weight_doubled=highest,
                source_donor_multiplicity=mult,donor=D,seed_terms=len(seed),
                seed=[(m,h,v) for (m,h),v in sorted(seed.items())],
                rational_plan_sha256=sh(rational),rotated_slots_sha256=sh(rotated),
                covector_sha256=sh(covfile),staged_routes_sha256=sh(stage),cases=C)
    (out/'H21-covariant-projection-stage.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print('H21 donor',D['initial_slot_after_projection'],'seed terms',len(seed),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('fixture',type=Path)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    run(a.fixture,a.out)
