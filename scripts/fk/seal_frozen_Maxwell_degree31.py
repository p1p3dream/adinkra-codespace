#!/usr/bin/env python3
"""Seal the exact first coupled Maxwell band and ordinary Euler check."""

import argparse
import json
from pathlib import Path
from statistics import median

from transport_frozen_Maxwell_receivers import digest


def run(root,out):
    def load(f):
        return json.loads((root/f).read_text())
    stage=load('manifest.json')
    cur=load('exact-first-descendant.json')
    cap=load('CRT-capacity.json')
    route=load('route-canaries.json')
    compiler=load('compiler-canaries.json')
    euler=load('verified-Euler.json')
    assert cur['inputs']['stage']==digest(root/'manifest.json')
    assert cur['inputs']['capacity']==digest(root/'CRT-capacity.json')
    assert euler['exact_first_descendant_sha256']==digest(root/'exact-first-descendant.json')
    assert euler['Euler_capacity_sha256']==digest(root/'Euler-capacity.json')
    assert route['stage_sha256']==stage['data_sha256']['stage.npz']
    assert compiler['independent_signed_modular_cells']==9587622
    assert route['complete_coordinate_operator_words_checked']==47413
    assert compiler['input_plan_sha256']=='39f9f534ba7c5edde96b51b9fc68cb33f676b89e5089bda7549853b9c3a52d80'
    assert euler['Rarita_Euler_contained_in_unchanged_descendant_row_space']
    assert euler['normalized_first_band_witness_satisfies_all_tested_Euler_rows']
    assert cur['normalized_witness_keeps_old_upper_input_proportions']
    assert (cur['exact_descendant_rank'],cur['exact_joint_metric_descendant_rank'],
            cur['exact_rank_with_normalization'],cur['affine_dimension_in_71_inputs'])==(4,13,14,57)
    assert cur['CRT_exact_nonzero_row_count']==cur['old_witness_nonzero_exact_descendant_rows']==17792
    assert cur['checked_gaussian_row_span_cells']==1263232
    Q=load('join257/joined-field.json')
    logs=(root/'joint-GPU.log').read_text().splitlines()
    raw=[json.loads(x) for x in logs[-2:]]
    for r,name in zip(raw,('joint','joint_and_normalization'),strict=True):
        a=Q['matrices'][name]
        assert (r['prime'],r['rows'],r['columns'],r['rank'])==(257,a['rows'],71,Q['ranks'][name])
        assert a['sha256']+'  '+name+'.coo' in logs
        assert a['sha256']==digest(root/'join257'/(name+'.coo'))
    times=[]
    upper=[]
    for k,h in cur['field_inputs'].items():
        path=f'CRT/{k}/degree31-residues.npz'
        assert digest(root/path)==h
        times.append(load(f'CRT/{k}/device.json')['timing_seconds_from_start']['literal_degree31_descendant'])
    for k in euler['field_files']:
        lab=f"{k['prime']}-{k['sign']}"
        path=f"EulerCRT/{lab}/degree31-residues.npz"
        assert digest(root/path)==k['sha256']
        upper.append(load(f'EulerCRT/{lab}/device.json')['timing_seconds_from_start']['ordinary_Euler_upper_bands'])
    assert len(times)==len(upper)==34 and len(cap['primes'])==17
    files=('manifest.json','CRT-capacity.json','Euler-capacity.json','compiler-canaries.json',
           'route-canaries.json','exact-first-descendant.json','verified-Euler.json','joint-GPU.log')
    out.write_text(json.dumps(dict(schema='11d-frozen-Maxwell-first-coupled-band-seal-v1',
        hashes={k:digest(root/k) for k in files},
        exact_rank_by_test=dict(metric=9,descendant=4,combined=13,combined_and_normalization=14,
                               Maxwell_Euler=0,Rarita_Euler=1),
        nonzero_exact_normalized_witness=True,
        covariant_inputs=71,normalized_surviving_affine_dimension=57,
        proven_old_metric_free_witness_rejected=True,
        exact_gaussian_reconstruction_prime_product_bits=cap['prime_product_bits'],
        exact_gaussian_output_numerator_bound_bits=cap['descendant_bound_bits'],
        GPU_median_seconds_to_first_descendant=median(times),
        GPU_median_seconds_to_first_descendant_and_Euler=median(upper),
        scope=('The exact-shell Maxwell matter packet satisfies the displayed upper bands, '
               'not the lower PBW identities or the metric selector. Does not supply off-shell K.')),
        indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('replay',type=Path)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    run(a.replay,a.out)
