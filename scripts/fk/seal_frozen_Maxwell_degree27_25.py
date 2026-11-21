#!/usr/bin/env python3
"""Seal the exact tail obstruction and the separate bottom volume necessity."""

import argparse
import json
from pathlib import Path
from statistics import median

from transport_frozen_Maxwell_receivers import digest


def run(root,out):
    def load(name):
        return json.loads((root/name).read_text())
    t=load('exact-degree27-25.json')
    b=load('bottom-requirement.json')
    e=load('bottom-endpoint-GPU.json')
    inv=load('H19-p6-inventory.json')
    cap=load('CRT-capacity.json')
    assert t['input_sha256']['previous_exact_basis']==digest(root/'exact-degree29-basis.json')
    assert t['input_sha256']['capacity']==digest(root/'CRT-capacity.json')
    assert t['input_sha256']['selected_field_rows']==digest(root/'export.json')
    assert t['input_sha256']['stage']==digest(root/'packet71/packet.json')
    assert t['input_sha256']['weights']==digest(root/'weighted/weighted-rows.npz')
    assert (t['degree27_exact_joint_rank'],t['degree27_exact_rank_with_Maxwell_normalization'],
            t['degree27_normalized_affine_dimension'])==(48,49,22)
    assert t['degree27_complete_row_span_cells']==1486598
    assert t['verified_exact_degree25_linear_obstruction_columns']==71
    assert t['no_degree25_normalized_witness_in_the_71_input_subspace']
    assert len(t['degree27_exact_normalized_witness'])==47
    assert len(t['exact_degree25_normalization_row_combination'])==17
    assert len(t['exact_selected_D25_row_numbers'])==6
    assert b['exact_active_Hodge_pairings_checked']==65536
    assert b['exact_active_volume_actions']==256
    assert b['nonzero_top_in_a_sector_forces_nonzero_degree16_in_that_sector']
    assert b['open_pair_radical_volume']['radical_volume_momentum_polynomial_degree']==8
    assert b['open_pair_radical_volume']['simple_raising_zero_checks']==5
    assert inv['receiver_maps']==166
    assert e['input_sha256']['endpoint']==digest(root/'endpoint/endpoint.json')
    assert e['input_sha256']['routes']==digest(root/'endpoint/A3-routes.bin')
    assert all(q['results'][0]['nonzero_source_slots']==44 for q in e['cases'])
    assert all(q['results'][0]['normalized_pointwise_rank']==1 for q in e['cases'])
    assert load('route-canaries.json')['complete_operator_words_checked']==47413
    keys=('d27','d27_norm','d25_probe','d25_probe_norm')
    shapes=load('rank/matrix-manifest.json')
    log=(root/'rank/device.log').read_text().splitlines()
    for k,r,p in zip(keys,map(json.loads,log[-4:]),(48,49,54,54),strict=True):
        assert (r['rank'],r['prime'],r['rows'],r['columns'])==(p,257,shapes[k]['rows'],71)
        assert shapes[k]['sha256']+'  '+k+'.coo' in log
        assert shapes[k]['sha256']==digest(root/f'rank/{k}.coo')
    for s,z in [('plus','tail71out'),('minus','tail71outminus')]:
        for n in (27,25):
            x=load(f'independent-D{n}-{s}.json')
            assert x['input_device_sha256']==digest(root/f'{z}/device.json')
            assert x['all_omitted_output_cells_in_the_slices_are_zero']
            if n==25:
                assert x['explicit_obstruction_probe_rows']==t['exact_selected_D25_row_numbers']
    times=[]
    for k,v in t['field_residue_files'].items():
        p0='tail71CRT/'+k
        assert digest(root/(p0+'/rows.npz'))==v
        z=load(p0+'/device.json')
        times.append(z['timing']['complete_lower_tail'])
    assert len(times)==54==2*len(cap['primes'])
    files=('exact-degree27-25.json','bottom-requirement.json','bottom-endpoint-GPU.json',
           'H19-p6-inventory.json','CRT-capacity.json','rank/device.log','route-canaries.json')
    out.write_text(json.dumps(dict(schema='11d-frozen-Maxwell-degree27-25-bottom-seal-v1',
        result_inputs_sha256={k:digest(root/k) for k in files},
        exact_degree27_normalized_witness=True,exact_degree27_affine_dimension_in_71_inputs=22,
        exact_degree25_normalization_obstruction_in_71_inputs=True,
        complete_normalized_Maxwell_momentum_degree_required_at_least=6,
        complete_normalized_Rarita_momentum_degree_required_at_least=6,
        complete_normalized_Einstein_momentum_degree_required_at_least=9,
        Maxwell_H19_pointwise_bottom_symbol_nonzero=True,Maxwell_H19_global_endpoint_rank_claimed=False,
        Gaussian_field_embeddings=len(times),GPU_median_seconds_per_selected_tail_replay=median(times),
        scope='The characteristic-zero tail verdict concerns the earlier 71 inputs. The bottom source-depth necessity applies to the full selected target; it is not an existence theorem or an off-shell gauge computation.'),
        indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('root','out'):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    run(a.root,a.out)
