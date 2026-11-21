#!/usr/bin/env python3
"""Check the finite minor certificates for the full momentum cutoff two."""

import argparse
from pathlib import Path

from probe_frozen_flat_mixed_weight33_completion import determinant
from run_frozen_flat_top_leading import load,put,sh


def checked_minor(rec, n):
    assert rec['rank']==n and len(rec['minor'])==n
    a=[[tuple(x) for x in r] for r in rec['minor']]
    assert all(len(r)==n for r in a)
    assert determinant(a)==tuple(rec.get('determinant',rec.get('gaussian_determinant')))!=(0,0)


def run(root,out):
    names=['exact.json','mixed-window-inventory.json','mixed-top-quadratic-obstruction.json',
           'mixed-weight33-leading.json','mixed-weight33-completion.json','mixed-weight32-leading-cyclic.json',
           'mixed-weight32-leading-real7.json']
    paths=[root/n for n in names]
    homo,inventory,top,leads,mixed33,mixed32,real32=map(load,paths)
    assert homo['target_and_image_dimensions']==[0,0,345488]
    assert homo['independent_off_shell_K_claim'] is False
    assert top['weight34_tangential_hom_dimension']==1 and top['leading_top_linear_summand_excluded']
    t=top['nonzero_augmented_minor']
    assert t['entries'][0][0]*t['entries'][1][1]-t['entries'][1][0]*t['entries'][0][1]==t['determinant']==2880
    assert {x['irrep_dimension']:x['excluded_by_leading_power'] for x in leads['cases']}=={
        32:False,320:True,1408:True}
    assert all(x['witness']['nonzero_integer_value'] for x in leads['cases'] if x['excluded_by_leading_power'])
    assert mixed33['leading_proof_sha256']==sh(paths[3])
    assert mixed33['covariant_quadratic_inputs']==3 and mixed33['highest_basis_size']-mixed33['highest_root_rank']==3
    assert mixed33['spinor_excluded_by_augmented_minor']
    checked_minor(mixed33['coefficient_column_rank'],3)
    checked_minor(mixed33['augmented_column_rank'],4)
    source,=[g for g in inventory['grades'] if g['combined_weight']==32]
    assert mixed32['complete_inventory_sha256']==sh(paths[1]) and mixed32['combined_weight']==32
    assert real32['complete_inventory_sha256']==sh(paths[1]) and real32['combined_weight']==32
    assert real32['extreme_null_momentum']=={'0':[1,0],'7':[1,0]}
    assert real32['remaining_leading_dimension_upper_bound']==0
    assert len(source['cases'])==len(mixed32['cases'])==11
    assert source['linear_donor_dimension']==27280 and mixed32['remaining_leading_dimension_upper_bound']==0
    for e,c,r in zip(source['cases'],mixed32['cases'],real32['cases'],strict=True):
        assert all(c[k]==v for k,v in e.items())
        assert all(r[k]==v for k,v in e.items())
        assert c['possible_leading_copies']==c['total_mixed_leading_copies']==0
        assert r['possible_leading_copies']==r['total_mixed_leading_copies']==0
        m=e['linear_donor_multiplicity']
        checked_minor(c['leading_power'],m)
        checked_minor(r['leading_power'],m)
        q=c['linear_root_basis']
        assert q['exact_root_rank']==q['cartesian_highest_slot_count']-m
        assert q==r['linear_root_basis']
    assert top['translation_sha256']==leads['fixture_sha256']==mixed33['fixture_sha256']==mixed32['translation_sha256']
    assert top['clifford_sha256']==mixed33['clifford_sha256']==mixed32['fixed_clifford_sha256']
    put(out,dict(schema='11d-strict-flat-three-form-entire-momentum-cutoff-two-v1',
        maximum_polynomial_momentum_degree=2,
        allows_mixed_PBW_and_mixed_momentum_before_imposing_equations=True,
        constant_and_linear_terms_forced_zero=True,
        strict_flat_three_form_target_and_frozen_image_dimension=345488,
        homogeneous_quadratic_dimensions_by_PBW=homo['quadratic_dimensions_by_exterior_degree'],
        linear_donor_channel_dimension_excluded_at_PBW30=27280,
        number_of_exact_weight32_multiplicity_minors_per_momentum=11,
        weight32_replays=2,
        PBW_hole_prolongation_hypothesis='linear-leading map acts on one alternating slot',
        higher_momentum_degrees_classified=False,independent_off_shell_K_claim=False,
        authoritative_inputs_sha256={p.name:sh(p) for p in paths}))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path);p.add_argument('out',type=Path)
    run(**vars(p.parse_args()))
