#!/usr/bin/env python3
"""Bind the actual highest X2 scalar-division replay and its CUDA cross-check."""
import argparse
import hashlib
import json
from math import gcd, prod
from pathlib import Path


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def load(path):
    return json.loads(path.read_bytes())


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('reference',type=Path)
    p.add_argument('normal',type=Path)
    p.add_argument('mutation',type=Path)
    p.add_argument('device_inputs',type=Path)
    p.add_argument('x5_reference',type=Path)
    p.add_argument('x5_cuda_reference',type=Path)
    args=p.parse_args()
    ref=load(args.reference)
    x5=load(args.x5_reference)
    assert ref['schema']=='11d-corrected-scalar-candidate-actual-X2-uncompressed-v1'
    assert ref['X5_source_receipt_sha256']==sha(args.x5_reference)
    assert ref['characteristic_zero_factorization'] and x5['characteristic_zero_factorization']
    assert len(ref['source_transcripts'])==len(x5['source_checks'])==6
    for a,b in zip(ref['source_transcripts'],x5['source_checks'],strict=True):
        assert a['column']==b['column'] and a['weight']==b['coefficient']
        assert a['terms']==b['terms'] and a['ordered_source_sha256']==b['source_sha256']
    inputs={Path(path).name:h for h,path in
            (l.split(maxsplit=1) for l in args.device_inputs.read_text().splitlines())}
    assert len(inputs)==9
    assert inputs['tables.bin']==load(args.x5_cuda_reference)['normalized_tables_sha256']
    routes={k['D']:k for k in ref['readout_routes']}
    assert set(routes)==set(range(8))
    for i,n in enumerate((1,-1,1,-1,-1,1,-1,1)):
        k=routes[i]
        assert (k['target'],k['numerator_of_i_over_8'])==(312+i,n)
        assert k['transported_terms']==x5['combined_terms']
        assert k['sha256']==inputs[f'route-{i}.bin']
    fields={q['prime']:q for q in ref['fields']}
    assert set(fields)=={1073741783,1073741723,1073741719}
    mod=prod(fields)
    assert mod==int(ref['prime_product'])
    assert mod>int(ref['signed_numerator_bound'])>0 and gcd(mod,ref['common_denominator'])==1
    assert all(q['multiplier_support'] and not q['leading']['residual_rows'] and not q['cubic']['residual_rows']
               for q in fields.values())
    cases={}
    for what,path in (('normal',args.normal),('mutation',args.mutation)):
        *r,t=[json.loads(line) for line in path.read_text().splitlines()]
        assert len(r)==3 and {q['prime'] for q in r}==set(fields)
        assert t['mutated']==(what=='mutation')
        for q in r:
            assert q['routed_terms']==sum(k['transported_terms'] for k in routes.values())
            assert q['errors']==0 and q['routed_terms']>0
            assert q['used_multiplier_slots']<=t['multiplier_capacity']
            assert q['used_residual_slots']<=t['residual_capacity']
            if what=='normal':
                f=fields[q['prime']]
                assert q['multiplier_support']==f['multiplier_support']
                for band in ('leading','cubic'):
                    assert q[f'{band}_residual']==f[band]['residual_rows']
                    assert q[f'{band}_witness']==f[band]['first_nonzero_residual']
            else:
                assert q['leading_residual'] and q['cubic_residual']
        cases[what]={'sha256':sha(path),'fields':r,'timing':t}
    raw=ref['frame_highest_exterior_test']['fields']
    assert len(raw)==3 and {r['prime'] for r in raw}==set(fields)
    # The charge denominator divides 4 (8*20 times that denominator
    # times the bracket denominator gives 640). The frame wedge trace
    # uses 1/21. The archived raw L1 upper-bounds the combined frame.
    assert ref['common_denominator']==640
    charge_l1_4=4*ref['charge_scaled_L1_bound']
    frame_bound=22*charge_l1_4*int(x5['raw_weight_sum'])
    assert frame_bound+7040<mod
    for r in raw:
        f=r['first_residual']
        assert r['residual_rows']>0 and (f['row'],f['momentum'],f['mask'])==(0,[0,0,255],4160513)
        assert f['real']==0 and (84*f['imaginary']+7040)%r['prime']==0
    out={'schema':'11d-corrected-actual-x2-scalar-quotient-verified-v1',
         'reference_sha256':sha(args.reference),'X5_receipt_sha256':sha(args.x5_reference),
         'input_sha256':inputs,'runs':cases,
         'frame_not_scalar_before_taking_vector_gauge_quotient':{
             'coefficient':'-1760i/21','basis':'charge normalized, p0^2 exterior mask 4160513, row 0',
             'scaled_numerator_bound':frame_bound,'common_denominator':84},
         'scope':'Exact actual highest X2 readout on the sole corrected scalar-preserving candidate. The matched geometric vector-gauge quotient is not the complete frozen physical K.'}
    print(json.dumps(out,indent=2,sort_keys=True))


if __name__=='__main__':
    main()
