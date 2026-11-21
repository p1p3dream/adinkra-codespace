#!/usr/bin/env python3
"""Exact grade-13 character ceilings and possible positive precursor pivots."""

import argparse
from collections import Counter
import json
from pathlib import Path

from check_frozen_g27_cartan_rank_dimensions import actual_fock
from classify_frozen_g27_cartan_deficit import dimension
from seal_frozen_literal_highest import inventory
from seal_frozen_precursor_normal_spin9 import grade_chars
from verify_descendant_prolongation_certificate import sha


def read(p):
    return json.loads(p.read_bytes())


def verify(root,reports):
    a=root/'physical-dual-typed-first-local-gauge-20261119'
    u=a/'frozen-null-flat-source-all-grades-20261119'
    paths={
        'clifford':root/'physical-fk-pure-primitive-source-20261119'/'null-clifford-section-complete-fixture.json',
        'grade17':a/'frozen-null-g17-literal-normal-tiles-20261119'/'sealed.json',
        'strict_factors':u/'sealed.json',
        'character':u/'positive-normal-rank-floor.json',
        'generic':u/'precursor-normal-spin9-torsion-bounds.json',
        'exact_quadratic_types':u/'precursor-quadratic-channels'/'final'/'sealed.json',
    }
    assert read(paths['grade17'])['grade17_rank']['all_literal_rows_reached']
    assert read(paths['strict_factors'])['strict_null_flat_matter_entirely_reached']
    G=Counter(actual_fock(read(paths['clifford'])).values())
    grade=grade_chars(G)
    source,target=grade[-14][1:]
    structural={w:n-min(n,source[w]) for w,n in target.items()}
    short={w:n for w,n in structural.items() if n}
    chars=read(paths['character'])['graded_bounds_on_minimal_active_column']['13']
    assert sorted((list(w),n,n*dimension(w)) for w,n in short.items())==[
        tuple(v) for v in chars['target_multiplicity_shortfall_by_weight']]
    assert len(target)==156 and len(short)==22
    by={tuple(row['doubled_highest_weight']):row for row in read(paths['generic'])['spin9_types']}
    units_only={}
    for row in read(paths['exact_quadratic_types'])['types']:
        w=tuple(row['doubled_highest_weight'])
        if row['multiplicities_exact'] and row.get('multiplicities_exponents_0_1_2_allowed')==[[row['generic_multiplicity'],0,0]]:
            assert not row['strict_projection_simple_factors']
            units_only[w]=row['generic_multiplicity']
    ranks=Counter()
    seen=set()
    evidence=inventory(root,13,reports)
    for f in reports:
        b=read(f)
        for x in b['blocks']:
            w=tuple(x['doubled_highest_weight'])
            cap=min(target[w],source[w])
            assert 0<=x['joint_rank_lower_bound']<=cap
            if 'independent_structural_cap_override' in x:
                assert x['independent_structural_cap_override']==cap
            seen.add(w)
            ranks[w]=max(ranks[w],x['joint_rank_lower_bound'])
    lo=sum(ranks[w]*dimension(w) for w in target)
    hi=sum(min(target[w],source[w])*dimension(w) for w in target)
    assert lo==evidence['rank_lower_bound_minimal_active_column']
    assert hi==chars['spin9_ceiling']
    assert sum(dimension(w)*n for w,n in short.items())==5288673
    # The upper portion of the literal precursor in this residue class is
    # onto its whole target at every g>=17, by grade-17 saturation and
    # right exterior multiplication. Its row pivots are all units.
    tiles=[]
    for w,n in sorted(short.items()):
        options=[]
        for g in (17,21,25,29,33):
            _,s,t=grade[-g-1]
            assert s[w]>=t[w]
            surplus=s[w]-t[w]
            if surplus:
                options.append(dict(source_grade=g,order=(g-13)//4,capacity=surplus))
        possible=min(n,sum(x['capacity'] for x in options))
        if w not in by or w in units_only:possible=0
        cap=min(target[w],source[w])
        tiles.append(dict(doubled_highest_weight=list(w),raw_target_multiplicity=target[w],
                          gauge_quotient_source_multiplicity=source[w],unit_rank_ceiling=cap,
                          actual_unit_rank_lower_bound=ranks[w],unit_rank_exact=ranks[w]==cap,
                          higher_source_options=options if possible else [],
                          positive_tile_rank_upper_bound=possible,
                          permanent_deficit_lower_bound=n-possible,
                          irrep_dimension=dimension(w)))
    return dict(schema='11d-frozen-grade13-typed-normal-targets-v1',
                scope='Literal metric quotient and three-form precursor. Positive tile caps are conditional on all grade-13 unit rank ceilings.',
                input_sha256={k:sha(p) for k,p in paths.items()},
                gpu_rank_evidence=evidence,
                exact_unit_rank_sectors=sum(ranks[w]==min(target[w],source[w]) for w in target),
                exact_structurally_deficient_unit_sectors=sum(x['unit_rank_exact'] for x in tiles),
                total_sectors=len(target),structural_shortfall_sectors=len(tiles),
                actual_or_structurally_zero_sectors=len(seen|{w for w in target if not source[w]}),
                unit_rank_regular_PBW_interval=[256*lo,256*hi],
                permanent_grade13_deficit_lower_bound_regular_PBW=256*sum(
                    x['permanent_deficit_lower_bound']*x['irrep_dimension'] for x in tiles),
                positive_tile_bound_after_unit_closure_regular_PBW=256*sum(
                    x['positive_tile_rank_upper_bound']*x['irrep_dimension'] for x in tiles),
                tested_types=tiles)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('reports',type=Path,nargs='+')
    print(json.dumps(verify(**vars(p.parse_args())),indent=2,sort_keys=True))
