#!/usr/bin/env python3
"""Seal the two wrong metric bands and the exact normalized Maxwell readout."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path


def digest(f):
    return sha256(f.read_bytes()).hexdigest()


def run(root,out):
    def load(f):
        return json.loads((root/f).read_text())
    def device(f,n):
        lines=(root/f).read_text().splitlines()
        return [json.loads(z) for z in lines[-n:]]
    stage=load('highest-weight-stage.json')
    ker=load('exact-kernel.json')
    L=load('global-wrong-metric.json')
    T=load('metric-cleared-top.json')
    N=load('next-band-character.json')
    assert ker['raw_stage_sha256']==digest(root/'highest-weight-stage.json')
    assert T['input_sha256']['global_metric']==digest(root/'global-wrong-metric.json')
    assert all(T['input_sha256'][k]==v for k,v in L['input_sha256'].items())
    assert L['input_sha256']['exact_kernel']==digest(root/'exact-kernel.json')
    assert ker['cases']['H29p']['exact_substitution_checks']==746704
    assert T['symbolic_vs_direct_metric']['coefficient_cells']==492030
    assert T['equivariant_top_A3_linear_momentum_multiplicity']==1
    assert (L['rank_over_Qi'],L['kernel_dimension'])==(2,16)
    assert len(T['extra_exact_top_polarizations'])==2
    c,d=map(Fraction,T['exact_top_readout'])
    assert c and not d
    cases=(('H31',17,stage['cases']['H31']['coo']),
           ('scale30p',8,stage['cases']['scale30p']['coo']),
           ('H29p-reduced',3998,ker['cases']['H29p']['coo']),
           ('global-wrong-metric',2,L['coo']))
    reports=device('device.log',3)+device('global-metric-device.log',1)
    for (name,rank,shape),v in zip(cases,reports,strict=True):
        assert v['rows']==shape['rows'] and v['columns']==shape['columns']
        assert v['rank']==rank and v['prime']==257
        assert digest(root/(name+'.coo'))==shape['sha256']
        raw=root/('global-metric-device.log' if name=='global-wrong-metric' else 'device.log')
        assert shape['sha256']+'  '+name+'.coo' in raw.read_text()
    mul=sum(z['exact_kernel_dimension'] for z in ker['cases'].values())
    assert mul==18 and N['equivariant_input_dimension']==71
    files=('highest-weight-stage.json','exact-kernel.json','global-wrong-metric.json',
           'metric-cleared-top.json','next-band-character.json','device.log','global-metric-device.log')
    out.write_text(json.dumps(dict(
        schema='11d-Maxwell-frozen-leading-global-metric-clear-v1',
        input_sha256={f:digest(root/f) for f in files},
        exact_covariant_input_dimension=mul,
        exact_global_metric_constraint_rank=2,
        exact_normalized_top_readout_affine_dimension=15,
        exact_readout_before_normalizing=str(c),
        normalize_archived_witness_by=str(1/c),
        first_lower_band_equivariant_input_dimension=71,
        scope=('The normalized top G32 readout and wrong metric R32/R30 are '
               'certified on the exact polynomial shell. The remaining metric '
               'bands and the coupled selected physical equations are open.')),
        indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('operands',type=Path)
    p.add_argument('output',type=Path)
    a=p.parse_args()
    run(a.operands,a.output)
