#!/usr/bin/env python3
"""Join exact low-weight solves and full-column field rank proofs for PBW27."""

import argparse
from math import comb
from pathlib import Path
import struct

from run_frozen_flat_top_leading import load,put,sh


def seal(root, ranks, out):
    inventory=root/'classification.inventory.json'
    classification=root/'classification.json'
    combined=root/'combined-heavy/layout.json'
    control=root/'combined-pbw28-calibration.json'
    I,C,S,A=map(load,(inventory,classification,combined,control))
    assert all(x['PBW_degree']==27 for x in (I,C,S))
    assert I['fixture_sha256']==C['fixture_sha256']==S['fixture_sha256']
    assert C['degree31_control_sha256']==I['degree31_control_sha256']
    assert S['inventory_sha256']==sh(inventory)
    assert C['momentum_degree']==2 and C['cases_completed']==26 and C['total_dominant_cases']==35
    assert len(A['cases'])==14 and sum(v['strict_nullity'] for v in A['cases'])==1
    assert I['donor_dimension']==C['donor_dimension']==165*comb(32,5)==33_227_040
    assert len(I['cases'])==35
    assert sum(x['irrep_dimension']*x['donor_multiplicity'] for x in I['cases'])==I['donor_dimension']
    small=C['decomposition']; big=S['packets']
    assert len(small)==26 and len(big)==9
    for e,case in zip(small,I['cases'][:26],strict=True):
        assert all(e[k]==v for k,v in case.items())
        assert e['highest_weight_slot_count']<=2000
        assert e['projected_trace_rank']==case['donor_multiplicity']
        assert e['strict_multiplicity']==0 and e['null_component_generators']==[]
    for j,(p,case) in enumerate(zip(big,I['cases'][26:],strict=True),26):
        assert p['ordinal']==j and all(p[k]==v for k,v in case.items())
        assert p['highest_weight_slot_count']>2000
        assert p['columns']==p['highest_weight_slot_count']+p['auxiliaries']
        f=combined.parent/p['signed_file']
        with f.open('rb') as stream:
            magic,m,n,N=struct.unpack('<8sQQQ',stream.read(32))
        assert magic==b'FKRSIG01' and (m,n,N)==(p['rows'],p['columns'],p['signed_entries'])
        assert f.stat().st_size==32+16*N and sh(f)==p['signed_sha256']
    fields={}
    for f in ranks:
        R=load(f)
        prime=R['prime']
        assert prime in (257,269) and prime not in fields
        assert S['gamma_injection_left_inverse_scale']%prime
        assert R['layout_sha256']==sh(combined) and R['all_tested_strict_kernels_zero']
        for e,p in zip(R['cases'],big,strict=True):
            assert e['prime']==prime
            assert all(e[k]==p[k] for k in ('ordinal','highest_weight','signed_sha256','columns','rows'))
            assert e['strict_kernel_zero'] and e['rank_lower_bound']==p['columns']
            x=e['sparse_elimination']
            assert x['prime']==prime and x['rows']==p['rows'] and x['columns']==p['columns']
            for y in e['device_sketches']:
                assert y['prime']==prime and y['source_rows']==x['tail_rows'] and y['columns']==x['tail_columns']
                assert y['input_nonzero']==x['tail_nonzero']
            r=max((y['rank_lower_bound'] for y in e['device_sketches']),default=0)
            assert x['sparse_rank']+r==p['columns']
        fields[prime]=sh(f)
    assert fields
    put(out,dict(schema='11d-frozen-pbw27-quadratic-strict-flat-target-exact-v1',
                 PBW_degree=27,momentum_degree=2,strict_quadratic_dimension=0,donor_dimension=I['donor_dimension'],
                 exact_rational_sectors=26,full_column_field_rank_sectors=9,checked_dominant_sectors=35,
                 field_rank_receipts_sha256=fields,inventory_sha256=sh(inventory),
                 rational_classification_sha256=sh(classification),combined_layout_sha256=sh(combined),
                 PBW28_calibration_sha256=sh(control),fixture_sha256=I['fixture_sha256'],
                 physical_off_shell_K_claim=False,mixed_PBW_claim=False))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('ranks',type=Path,nargs='+')
    a=p.parse_args()
    seal(a.root,a.ranks,a.out)
