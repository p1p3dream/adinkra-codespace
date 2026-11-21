#!/usr/bin/env python3
"""Bind the exact Maxwell, Lorentz covariance and right-charge proof receipts."""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path


def seal(chart, matter, results):
    files = dict(
        chart=chart/'chart/full-Maxwell-exact-null-chart.json',
        matter=matter/'sealed-pure-Maxwell-exact.json',
        candidate=matter/'candidate.json',
        upper=chart/'chart/upper13.json',
        metric_basis=chart/'chart/metric-basis-exact.json',
        selector=chart/'exact-selector/selector-all-coordinates-exact.json',
        covariance=chart/'covariance/global-A3-covariance.json',
        mutation=chart/'covariance/mutation.json',
        right=chart/'right-charge-bridges.json',
        top=results/'frozen-null-top-volume-readout-20261119/sealed.json',
        ordinary=results/'frozen-null-ordinary-generators-20261119/sealed.json',
        normal_support=results.parent/'physical-component-curvature-quotient-20261119/selected-physical-normal-equation-kernel.json',
    )
    hashes={k:sha256(f.read_bytes()).hexdigest() for k,f in files.items()}
    data={k:json.loads(f.read_text()) for k,f in files.items()}
    c,m,s=(data[k] for k in ('chart','matter','selector'))
    assert c['hashes']=={k:hashes[k] for k in ('matter','metric_basis','selector')}
    v,u=(data[k] for k in ('candidate','upper'))
    assert hashes['upper']==v['hashes']['upper'] and len(v['candidate'])==163
    assert v['exact_verified_pivot_rows']==len(v['source_columns'])==172
    assert len(u['rows'])==13
    for row in u['rows']:
        x=y=Fraction(0)
        for j,a,b in v['candidate']:
            k=v['source_columns'][j]
            if k>=71:continue
            g,h=map(int,row[k])
            a,b=Fraction(a),Fraction(b)
            x+=g*a-h*b
            y+=g*b+h*a
        assert (x,y)==(0,0)
    assert (str(c['top_normalization']),str(c['matter_bottom']))==('-2',str(-2**97))
    assert m['characteristic_zero_verified'] and s['characteristic_zero_all_32']
    assert sum(m['exact_constraint_rows'].values())==229679 and len(m['residue_receipts'])==280
    assert c['full_metric_matching_rows']==len(s['full_metric_coordinates'])==5908
    assert c['all_32_selector_rows']==s['selector_rows']==79672 and len(s['full_field_hashes'])==282
    assert c['metric_selected_rank']==22
    sy=data['covariance']['symbols']
    assert sum(r['checked_identities'] for r in sy.values())==2805572550
    assert all(x['nonzero_root_residuals']==[0]*10 for x in sy.values())
    assert all(data['mutation']['symbols']['cubic']['nonzero_root_residuals'])
    tests=data['right']['cases']
    assert len(tests)==4
    assert all((x['all_charge_Maxwell_to_Rarita'],x['all_charge_Rarita_to_Einstein_projection'])==(128,44) for x in tests)
    assert data['top']['global_exact_shell_top_volume_isomorphism_to_ordinary_Euler_curvature_module']
    dims=data['ordinary']['generator_dimensions_by_coefficient_degree']
    assert sorted(dims.values())==[330,1144,1408]
    data=dict(schema='11d-frozen-selected-exact-shell-global-evidence-v1',
        archived_inputs=hashes,exact_upper_residuals_checked=13,exact_lower_residuals_checked=229679,
        full_literal_metric_match=5908,covariance_root_coordinates_checked=2805572550,
        fibre_supercharge_bridges={'Maxwell_to_Rarita':128,'Rarita_to_Einstein_projection':44},
        proof='Parabolic transport of the exact Maxwell lift, homogeneous right charge bridges and Weyl representation isolation.',
        scope='Evidence for the companion selected exact-shell proof; not off-shell gauge arrows or the canonical cubic rerun.')
    (chart/'selected-global-evidence.json').write_text(json.dumps(data,indent=2,sort_keys=True)+'\n')
    print('Verified characteristic-zero receipts, 13 upper equations and bridge ranks')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for x in ('chart','matter','results'):p.add_argument(x,type=Path)
    seal(**vars(p.parse_args()))
