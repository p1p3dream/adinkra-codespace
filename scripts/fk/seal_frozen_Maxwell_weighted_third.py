#!/usr/bin/env python3
"""Seal the exact degree-29 Maxwell witness and all replay controls."""

import argparse
import json
from pathlib import Path
from statistics import median

from transport_frozen_Maxwell_receivers import digest


def run(root,out):
    def load(k):
        return json.loads((root/k).read_text())
    E=load('third-band-exact-71.json')
    M=load('metric-independent-check.json')
    C=load('weighted71-capacity-exact.json')
    W=load('weighted-fast/weighted-rows.json')
    P=load('packet71/packet.json')
    N=load('native-route-canaries.json')
    assert E['input_sha256']['packet']==digest(root/'packet71/packet.json')
    assert E['input_sha256']['weights']==W['weighted_operand_sha256']==digest(root/'weighted-fast/weighted-rows.npz')
    assert E['input_sha256']['capacity']==M['capacity_sha256']==digest(root/'weighted71-capacity-exact.json')
    assert M['metric_bank_sha256']==digest(root/'packet71/metric-gauge.npz')
    assert C['denominator']['Metric26']==C['denominator']['Metric24']==1
    assert (E['rank_joint_old_and_new'],E['rank_with_normalization'],
            E['normalized_affine_dimension_in_this_subspace'])==(34,35,36)
    assert E['nonzero_exact_rows']==dict(D29=3174,E29=44,Metric26=11268,Metric24=0)
    assert len(E['certified_exact_normalized_witness'])==31
    assert N['complete_operator_words_checked']==47413
    assert N['compiled_route_sha256']==digest(root/'packet71/A3-routes.bin')
    assert W['sizes']['Maxwell_E28']==0 and W['sizes']['D29']==3240
    primes=[]
    time=[]
    assert len(E['field_hashes'])==2*len(C['primes'])
    for field,h in E['field_hashes'].items():
        z=root/'weighted71CRT'/field
        assert digest(z/'rows.npz')==h
        r=load('weighted71CRT/'+field+'/device.json')
        assert r['packet_sha256']==E['input_sha256']['packet']
        assert r['weighted_sha256']==E['input_sha256']['weights']
        time.append(r['timing']['metric_charts'])
    for s in ('plus','minus'):
        K=load(f'third-raw-control-{s}.json')
        assert K['input_device_sha256']==digest(root/f'weighted71CRT/257-{s}/device.json')
        assert K['all_omitted_output_cells_in_the_slices_are_zero']
        assert K['independent_all_descendant_cells']==12745920
        z=load(f'weighted-check-{s}.json')
        assert z['D31']['left_out_rows']==0 and z['A3']['left_out_rows']==0
    U=load('weighted71-rank/stage.json')
    log=(root/'weighted71-rank/device.log').read_text().splitlines()
    for s,r,n in zip(('joint','norm'),map(json.loads,log[-2:]),(34,35),strict=True):
        assert (r['prime'],r['rank'],r['rows'],r['columns'])==(257,n,U[s]['rows'],71)
        assert U[s]['sha256']+'  '+s+'.coo' in log
        assert U[s]['sha256']==digest(root/f'weighted71-rank/{s}.coo')
    keys=['third-band-exact-71.json','weighted71-capacity-exact.json','metric-independent-check.json',
          'weighted-fast/weighted-rows.json','native-route-canaries.json','third-raw-control-plus.json',
          'third-raw-control-minus.json','weighted71-rank/device.log']
    out.write_text(json.dumps(dict(schema='11d-frozen-Maxwell-third-band-exact-witness-seal-v1',
        inputs_sha256={k:digest(root/k) for k in keys},
        lower_bands_certified=dict(matter_descendant=29,Rarita_Euler=29,Maxwell_Euler=28,metric=26),
        old_first_coupled_band_witness_fails_new_constraints=True,
        exact_new_normalized_witness_support=31,exact_joint_rank_in_71_inputs=34,
        exact_normalized_affine_dimension_in_71_inputs=36,
        full_176_input_rank_claimed=False,entire_metric_curvature_of_the_concrete_witness_is_zero=True,
        Gaussian_field_embeddings=len(time),GPU_median_seconds_per_weighted_replay=median(time),
        scope='A normalized witness through degree29 on the exact shell. No lower matter, metric selector, or off-shell K conclusion.'),
        indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('operands',type=Path)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    run(a.operands,a.out)
