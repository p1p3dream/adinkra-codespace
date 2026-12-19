#!/usr/bin/env python3
"""Seal the complete normal factors of the B4 types whose weight ceiling is one."""

import argparse
from collections import Counter
import json
from pathlib import Path

from check_frozen_g27_cartan_rank_dimensions import V,S,actual_fock,exterior,orbit,prodchar
from classify_frozen_g27_cartan_deficit import dimension
from frozen_spin9_extremal import hw_mults
from seal_frozen_literal_highest import inventory
from seal_frozen_precursor_normal_spin9 import grade_chars
from verify_descendant_prolongation_certificate import sha


def strict_types(delta,F):
    # The degree 15 wedge onto V tensor S is surjective; its remaining
    # flat family is extended by the independent b socle vector.
    two=exterior(V,2)
    v=Counter(V)
    s=Counter(S)
    low=Counter()
    for d in delta['degrees']:
        r=d['exterior_degree']
        if r not in (12,13,14):continue
        assert d['rank_exact']
        image=Counter({w:b['ranks'][0] for b in d['dominant_blocks'] for w in orbit(b['Cartan_weight_doubled'])})
        c=prodchar(two,exterior(S,r))
        assert c.total()-image.total()==(4004,4928,2145)[r-12]
        low+=c-image
    high=(prodchar(two,exterior(S,15))-prodchar(v,s))+two+v
    assert high.total()==477
    strict=prodchar(low+high,F)
    assert strict.total()*256==757202944
    return Counter(hw_mults(strict))


def verify(results,ranks,require):
    r=results/'physical-dual-typed-first-local-gauge-20261119'
    p=dict(channels=r/'frozen-null-flat-source-all-grades-20261119'/'precursor-normal-spin9-torsion-bounds.json',
           strict_delta=r/'frozen-flat-A3-null-cartan-exact.json',
           strict_factor=r/'frozen-strict-normal-elementary-divisors.json',
           clifford=results/'physical-fk-pure-primitive-source-20261119'/'null-clifford-section-complete-fixture.json')
    m,delta,strict,cl=[json.loads(v.read_text()) for v in p.values()]
    assert strict['normal_exponent_two_or_higher_multiplicity']==0
    choices={tuple(d['doubled_highest_weight']):d for d in m['spin9_types'] if d['exponent_ceiling']==1}
    assert len(choices)==6
    F=Counter(actual_fock(cl).values())
    target_strict=strict_types(delta,F)
    assert all(target_strict[w]==0 for w in choices)
    columns=grade_chars(F)
    best={}
    for path in ranks:
        j=json.loads(path.read_text())
        grade=j['source_grade']
        assert grade in (13,15,17)
        inventory(results,grade,[path])
        for b in j['blocks']:
            w=tuple(b['doubled_highest_weight'])
            if w not in choices:continue
            key=grade,w
            if key not in best or b['joint_rank_lower_bound']>best[key]['joint_rank_lower_bound']:
                best[key]=b
    out=[]
    for w,d in sorted(choices.items()):
        g=d['generic_multiplicity']
        nlo=nhi=0
        checked=[]
        for beta,(_,S,T) in sorted(columns.items(),reverse=True):
            u=min(S[w],T[w])
            if not u:continue
            grade=-beta-1
            b=best.get((grade,w))
            lo=b['joint_rank_lower_bound'] if b else 0
            assert 0<=lo<=u
            nlo+=lo
            nhi+=u
            checked.append(dict(grade=grade,lower=lo,upper=u,input_sha256=b['input_sha256'] if b else None))
        assert nhi==d['null_unit_multiplicity_upper_bound'] and nlo<=nhi<=g
        out.append(dict(doubled_highest_weight=w,irrep_dimension=dimension(w),generic_multiplicity=g,
                        unit_factor_multiplicity_interval=[nlo,nhi],simple_q_factor_multiplicity_interval=[g-nhi,g-nlo],
                        strict_matter_factors=0,higher_factors=0,exact=nlo==nhi,grades=checked))
    exact=sum(d['exact'] for d in out)
    assert not require or exact==6, [b for b in out if not b['exact']]
    return dict(schema='11d-frozen-ordinary-simple-normal-type-check-v1',
                input_sha256={k:sha(v) for k,v in p.items()},
                gpu_rank_report_sha256={f'{i}:{x.name}':sha(x) for i,x in enumerate(ranks)},
                types=out,exact_types=exact,total_types=len(out),
                units_lower_bound_regular_PBW=sum(b['unit_factor_multiplicity_interval'][0]*b['irrep_dimension'] for b in out)*256,
                simple_factors_lower_bound_regular_PBW=sum(b['simple_q_factor_multiplicity_interval'][0]*b['irrep_dimension'] for b in out)*256,
                scope='Six exact generic Spin(9) types with maximum normal exponent one. The strict projection has no torsion in these types.')


def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('results',type=Path)
    a.add_argument('ranks',nargs='+',type=Path)
    a.add_argument('--require-full',action='store_true')
    z=a.parse_args()
    print(json.dumps(verify(z.results,z.ranks,z.require_full),indent=2,sort_keys=True))


if __name__=='__main__':
    main()
