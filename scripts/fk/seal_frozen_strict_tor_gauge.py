#!/usr/bin/env python3
"""Replay the literal Koszul cycle and first-grade descendant witness."""
import argparse
import hashlib
import json
from collections import Counter
from itertools import combinations
from math import comb
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / 'results/fk_eq40_20261031'
CL = RESULTS / 'physical-fk-pure-primitive-source-20261119/null-clifford-section-complete-fixture.json'
OLD = RESULTS / 'physical-dual-typed-first-local-gauge-20261119/frozen-gauge-tower-minimum.json'
REPAIR = RESULTS / 'physical-fk-frozen-pure-gauge-repairs-20261119/sealed.json'
AXES = tuple(range(11))


def wedge(v):
    for a in AXES:
        if a not in v:
            yield tuple(sorted((a,*v))), a, (-1)**sum(b<a for b in v)


def contract(cycle):
    d=Counter()
    for (p,out,k),u in cycle.items():
        for j,b in enumerate(k):
            d[(tuple(sorted((*p,b))),out,k[:j]+k[j+1:])]+=(-1)**j*u
    return {k:v for k,v in d.items() if v}


def run():
    charges=json.loads(CL.read_text())['C_inverse_columns']
    assert sorted(r for r,_ in charges)==list(range(32)) and all(abs(s)==1 for _,s in charges)
    old=json.loads(OLD.read_text())['universal_descendant_obstruction_on_factored_source']
    exact={}
    for word in combinations(AXES,3):
        for to,a,s in wedge(word):
            for d,(r,c) in enumerate(charges):
                idx=(word,to,a,r,d)
                assert idx not in exact
                exact[idx]=s*c
    assert len(exact)==old['left_p_linear_nonzero_coefficient_records']==42240
    k=(tuple(old['sample_input_form']),tuple(old['sample_output_form']),old['sample_momentum_axis'],
       old['sample_charge_row'],old['sample_PBW_derivative'])
    assert exact[k]==old['sample_integer_coefficient']!=0

    # The coefficient of each pair is exactly the literal gauge image of that
    # pair. Their degree-one support already witnesses all 55 minimal heads.
    cycle={((a,),out,word):s for word in combinations(AXES,2) for out,a,s in wedge(word)}
    assert len(cycle)==55*9
    assert len({(p,out) for p,out,_ in cycle})==len(cycle)
    assert not contract(cycle)
    bad=cycle.copy()
    bad[next(iter(bad))]*=-1
    assert contract(bad)
    dims=[comb(11,j) for j in (2,1,0)]
    repair=json.loads(REPAIR.read_text())['constrained']
    assert repair['minimal_syzygy_ranks']==[dims[0]+32,*dims[1:]]
    assert repair['generic_component_rank']==45+32
    text=json.dumps(sorted((k,v) for k,v in cycle.items()),separators=(',',':'))
    return dict(schema='11d-literal-form-gauge-central-tor2-v1',
        coordinate_fixture_sha256={str(f.relative_to(ROOT)):hashlib.sha256(f.read_bytes()).hexdigest()
                                   for f in (CL,OLD,REPAIR)},
        first_momentum_descendant=dict(left_nonzero_cells=len(exact),right_minimum_degree=2,
            input_form=k[0],output_form=k[1],axis=k[2],charge=k[3],derivative=k[4],value=exact[k]),
        constrained_saturation=dict(form_minimal_free_resolution_ranks=dims,
            total_matter_minimal_free_resolution_ranks=repair['minimal_syzygy_ranks'],
            gauge_cycle_polynomial_cells=len(cycle),gauge_cycle_sha256=hashlib.sha256(text.encode()).hexdigest(),
            first_coefficient_degree=1,minimum_boundary_coefficient_degree=2,
            koszul_cycle_residuals=0,sign_mutation_detected=True),
        scope='Coefficient controls for the central Tor_2 obstruction; see accompanying proof for its module scope.')


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('out',type=Path)
    f=a.parse_args().out
    f.parent.mkdir(parents=True,exist_ok=True)
    f.write_text(json.dumps(run(),indent=2,sort_keys=True)+'\n')
