#!/usr/bin/env python3
"""Seal complete lower Maxwell source covariants and zero metric bands."""

import argparse
import json
from pathlib import Path

from transport_frozen_Maxwell_receivers import digest


def run(root,out):
    def load(rel):
        return json.loads((root/rel).read_text())
    cat=load('catalogue.json')
    X=load('donor-transfer.json')
    recv=load('received/received.json')
    met=load('metric-R28.json')
    D=load('descendant/descendant-bank.json')
    assert X['input_sha256']['catalogue']==digest(root/'catalogue.json')
    assert recv['donor_transfer_sha256']==digest(root/'donor-transfer.json')
    assert recv['catalogue_sha256']==digest(root/'catalogue.json')
    assert met['input_sha256']['received']==digest(root/'received/received.json')
    assert sum(k['columns'] for k in recv['cases'])==cat['total_lower_maps']==53
    assert D['fixture_sha256']==cat['fixture_sha256']==X['input_sha256']['Clifford']
    assert D['operator_sha256']==digest(root/'descendant/raw-DA3-primitive-curl.npz')
    assert D['literal_inputs']==D['reconstructed_E_nabla_A_plus_W2_E_psi_over_four']==5280
    assert D['trace_band_kill_controls']==352
    assert X['complex_null_covector']==D['complex_null_covector']==met['complex_null_momentum']
    assert len(X['exact_donor_terms'])==37
    assert met['exact_lower_correction_to_old_top_witness']==[]
    assert met['independent_fixed_witness_second_open_chart']['nonzero_R28_chart_cells']==0
    assert (met['R_28_rank_over_Qi'],met['all_three_metric_bands_rank_over_Qi'])==(7,9)
    assert len(met['exact_all_three_nullspace'])==62
    raw=(root/'gpu-ranks.log').read_text()
    ranks=dict(zip(('H3','H2','H1','H0'),
                   (json.loads(x) for x in raw.splitlines()[-4:]),strict=True))
    checks=0
    cases=[]
    for cap in recv['cases']:
        label=cap['slot']
        assert cap['received_sha256']==digest(root/('received/'+label+'.npz'))
        assert cap['source_stage_sha256']==digest(root/(label+'/stage.json'))
        assert cap['source_kernel_sha256']==digest(root/(label+'/exact-kernel.json'))
        k=load(label+'/exact-kernel.json')['cases'][label]
        checks+=k['exact_substitution_checks']
        if label in ranks:
            stat=ranks[label]
            q=k['coo']
            name=label+'-reduced.coo'
            assert digest(root/(label+'/'+name))==q['sha256']
            assert q['sha256']+'  '+name in raw
            assert (stat['rows'],stat['columns'],stat['rank'],stat['prime'])==(
                q['rows'],q['columns'],k['exact_reduced_rank'],257)
        cases.append(dict(slot=label,dimension=cap['columns'],
                          highest_weight_original_columns=k['raw_cols']))
    ml=(root/'metric-R28-device.log').read_text().splitlines()
    assert ml[0].split()[0]==digest(root/'metric-R28.coo')==met['coo']['sha256']
    m=json.loads(ml[1])
    assert (m['rows'],m['columns'],m['rank'],m['prime'])==(5186,71,7,257)
    for j in range(4):
        k=f'W{j}'
        assert X['input_sha256'][k]==digest(root/(k+'/stage.json'))
        assert X['input_sha256'][k+'-kernel']==digest(root/(k+'/exact-kernel.json'))
    files=('catalogue.json','donor-transfer.json','received/received.json','metric-R28.json',
           'gpu-ranks.log','metric-R28-device.log','descendant/descendant-bank.json')
    out.write_text(json.dumps(dict(schema='11d-frozen-Maxwell-next-metric-covariant-seal-v1',
        input_sha256={f:digest(root/f) for f in files},
        exact_lower_source_types=cases,total_covariant_parameters=71,
        highest_weight_original_row_substitutions=checks,
        R28_exact_rank=7,combined_metric_exact_rank=9,
        affine_parameters_after_normalizing_top_Maxwell_and_zeroing_all_three_metric_bands=61,
        old_normalized_top_witness_has_zero_entire_metric_curvature=True,
        entire_degree31_matter_descendant_applied_to_source=False,
        scope=('At the open covariant pair, the source basis and complete metric truncation '
               'are exact. The specific older H29 witness has no lower metric bands. '
               'The literal matter transform is staged but not contracted with the source.')),
        indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('replay',type=Path)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    run(a.replay,a.out)
