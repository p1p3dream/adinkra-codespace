#!/usr/bin/env python3
"""Bind exact rank and coefficient inputs to the polynomial gauge-split proof."""
import argparse
from hashlib import sha256
from math import comb
from pathlib import Path
import json

from seal_frozen_strict_tor_gauge import run as replay_cycle


def seal(root, out):
    files={p.name:p for p in out.glob('*-replay.json')}
    keys=('timelike-independent','ordinary-target','metric-selector','strict-potential')
    desc,curv,metric,strict=(json.loads(files[k+'-replay.json'].read_bytes()) for k in keys)
    assert desc['psi_image_dimension']==0 and desc['second_rows']==168960
    assert desc['first']=={'literal_rows':63360,'Dpsi_kernel_dimension':130,'allowed_A3_dimension':120}
    assert strict['kernel_on_timelike_fibre']==0 and strict['gram_positive_lower_bound']==32
    assert strict['gram_pairs_compared_coefficientwise']==2025
    assert all(z['ordinary_gauge_ranks']==[11,45,32] for z in curv['chart_checks'])
    assert all(z['ordinary_curvature_ranks']==[55,120,320] for z in curv['chart_checks'])
    assert metric['pure_Rarita_gauge_response_is_metric_gradient_polynomial_checks']==11264
    expected={
        'timelike-independent':'physical-fk-unchanged-descendant-prolongation-20261119/timelike-verifier.json',
        'ordinary-target':'physical-component-curvature-quotient-20261119/chart-checks.json',
        'metric-selector':'physical-component-curvature-quotient-20261119/metric-selector-forces-Einstein-smooth-null.json',
        'strict-potential':'physical-dual-typed-first-local-gauge-20261119/frozen-flat-A3-timelike-gram.json',
    }
    receipts={}
    for k in keys:
        f=files[k+'-replay.json']; previous=root/expected[k]
        assert json.loads(f.read_bytes())==json.loads(previous.read_bytes())
        receipts[k]=dict(replayed_sha256=sha256(f.read_bytes()).hexdigest(),
                         predecessor_sha256=sha256(previous.read_bytes()).hexdigest(),
                         predecessor=str(previous.relative_to(root)))
    cycle=replay_cycle()
    ranks=cycle['constrained_saturation']['total_matter_minimal_free_resolution_ranks']
    assert ranks==[comb(11,2)+32,11,1] and ranks[0]-ranks[1]+ranks[2]==77
    report=dict(schema='11d-universal-polynomial-compatible-potential-split-v1',
        exact_coefficient_inputs=receipts, form_resolution_replay=cycle,
        generic_matter_gauge_rank_per_PBW_word=77,
        generic_all_gauge_rank_when_selector_imposed_per_PBW_word=88,
        independent_polynomial_matter_curvature_rank_with_descendant=0,
        independent_polynomial_all_curvature_rank_with_descendant_and_selector=0,
        minimal_gauge_resolution_ranks_per_PBW_word=dict(matter=ranks,all=[ranks[0]+11,*ranks[1:]]),
        forced_central_Tor_dimensions_if_matter_gauges_lift=[z*2**32 for z in ranks],
        applies_after_taking_kernel_on_nonflat_central_base_change=False,
        scope='Linear regular operator maps into the free ordinary PBW potential slots; module splitting proved separately.')
    (out/'sealed.json').write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('root',type=Path)
    a.add_argument('out',type=Path)
    p=a.parse_args()
    seal(p.root,p.out)
