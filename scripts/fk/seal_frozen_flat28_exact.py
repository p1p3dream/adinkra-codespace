#!/usr/bin/env python3
"""Bind the full PBW28 rational substitution to its target and lower cutoff."""

import argparse
from pathlib import Path

import numpy as np

from run_frozen_flat_top_leading import load, put, sh
from seal_frozen_flat29_degree3 import determinant


def run(classification,anchor,signed,exclude,minor,donor,holdout,candidate,out):
    C=load(classification)
    assert C['PBW_degree']==28 and C['momentum_degree']==2 and C['complete_target_classification']
    assert C['cases_completed']==C['total_dominant_cases']==len(C['decomposition'])==41
    w,=[a for a in C['decomposition'] if a['strict_multiplicity']]
    assert w['strict_multiplicity']==1 and w['highest_weight']==[6,6,6,0,0]
    assert w['irrep_dimension']==C['strict_quadratic_dimension']==182182
    S=load(signed/'layout.json'); A=load(anchor/'layout.json')
    assert A['highest_weight']==S['highest_weight']==w['highest_weight']
    assert A['classification_sha256']==S['classification_sha256']==sh(classification)
    assert S['minimum_source_momentum_degree']==S['maximum_source_momentum_degree']==4
    assert S['donor_dimension']==A['donor_dimension']==182182
    T=load(exclude)
    assert T['input_sha256']['classification']==sh(classification)
    assert T['characteristic_zero_exclusion'] and T['source_dimension']==408
    assert T['characteristic_zero_rank']==399 and T['characteristic_zero_augmented_rank']==400
    J=T['minor']
    assert sh(minor)==J['sha256'] and J['determinant']==145 and T['prime']==257
    m=np.fromfile(minor,dtype='<u2').reshape(400,400)
    assert determinant(m,T['prime'])==145
    H=load(holdout)
    assert H['prime']==277 and H['coefficient_components']==2508 and H['disagreements']==0
    x=candidate/'checked-quartic-full.json'
    U=load(x); L=U['literal']
    assert U['characteristic_zero_claim'] and U['full_literal_residuals_zero']
    assert U['digits']==1408 and U['denominator_bits']==H['denominator_bits']==4442
    assert U['proposed_denominator_sha256']==H['denominator_sha256']
    R=U['signed_root_checks']
    assert set(R)=={'H23','scale24','H21','scale22'}
    assert all(a['nonzero_real_residuals']==a['nonzero_imag_residuals']==0 for a in R.values())
    for z in S['leading_source_anchor_cases']:
        q=R[z['name']]
        assert q['input_sha256']==z['signed_sha256']==sh(signed/z['signed_coo'])
        assert q['rows']==z['rows']
    assert U['checked_signed_root_rows']==sum(z['rows'] for z in R.values())==5225544
    B=load(donor)
    assert B['all_rows_and_donor_values_match'] and B['anchor_sha256']==sh(anchor/'layout.json')
    assert B['literal_stage_sha256']==L['literal_stage_sha256']
    assert B['nonzero_prescribed_rows']==L['nonzero_normalization_rows']==1
    assert B['rows_checked']==L['weighted_literal_A3_rows']==335626
    assert L['weighted_literal_metric_rows']==196856 and L['typed_total_rows']==621944
    assert L['literal_nonzero_residual_rows']==0 and L['scale_mutation_rejected']
    results={}
    for k,r in U['candidate'].items():
        p=candidate/r['file']
        assert r['signed_twos_complement'] and r['byte_order']=='little'
        n,d=r['shape']; assert d==2 and p.stat().st_size==n*d*r['integer_bytes']
        assert sh(p)==r['payload_sha256']
        assert int(r['common_denominator']).bit_length()==U['denominator_bits']
        results[k]=r
    assert {k:r['shape'] for k,r in results.items()}=={'coefficients':[1254,2],'weighted-source':[1134792,2]}
    assert results['coefficients']['common_denominator']==results['weighted-source']['common_denominator']
    put(out,dict(schema='11d-frozen-PBW28-quadratic-literal-characteristic-zero-v1',
        highest_weight=w['highest_weight'],pure_target_exterior_degree=28,pure_target_momentum_degree=2,
        irreducible_target_dimension=182182,minimum_source_momentum_degree=4,
        scope='Exactly the unchanged frozen reduced polynomial null shell, not an off-shell gauge arrow.',
        full_root_equation_count=5225544,full_literal_equation_count=621944,
        exact_three_form_prescribed_and_quotient_metric_zero=True,original_degree3_minor_mod257=145,
        exact_highest_seed_witness=True,denominator_bits=4442,candidate_payloads=results,
        input_sha256={k:sh(v) for k,v in dict(classification=classification,lower_exclusion=exclude,
            lower_minor=minor,donor_row_check=donor,exact_substitution=x,additional_field_check=holdout,
            anchor_layout=anchor/'layout.json',quartic_signed_layout=signed/'layout.json').items()},
        independent_off_shell_K_claim=False,irreducibility_claim=False))


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('classification','anchor','signed','exclude','minor','donor','holdout','candidate','out'):
        a.add_argument(k,type=Path)
    run(**vars(a.parse_args()))
