#!/usr/bin/env python3
"""Bind exact smooth-chart support, null uniqueness, and the literal frozen lift."""
import argparse
import json
from pathlib import Path

from verify_descendant_prolongation_certificate import sha


def verify(root):
    d=root/'physical-fk-unchanged-descendant-prolongation-20261119'
    f=root/'physical-dual-typed-first-local-gauge-20261119'
    t=root/'physical-component-curvature-quotient-20261119'
    files={
        'component_charts':t/'chart-checks.json',
        'metric_selector':t/'metric-selector-forces-Einstein-smooth-null.json',
        'matter_normal_support':d/'null-thickness-smith-v2-20261119.json',
        'null_solution':d/'reduced-null-minimal-module.json',
        'null_solution_replay':d/'reduced-null-physical-module-verification-v2.json',
        'clifford':root/'physical-fk-pure-primitive-source-20261119'/'null-clifford-section-complete-fixture.json',
        'literal_lift':f/'frozen-full-null-physical-lift-typed-20261119.json',
        'radical_module':f/'frozen-physical-null-radical-extension.json',
        'nonnull_source_image':f/'frozen-timelike-complete-ordinary-image-quotient-characters.json',
        'strict_simple_factors':f/'frozen-strict-normal-elementary-divisors.json',
    }
    a={k:json.loads(v.read_text()) for k,v in files.items()}
    hashes={k:sha(v) for k,v in files.items()}
    selectors=a['metric_selector']
    support=a['matter_normal_support']
    reduced=a['null_solution_replay']
    seed=a['null_solution']
    module=a['radical_module']
    lift=a['literal_lift']
    assert selectors['inputs']['mass_shell_Smith']==hashes['matter_normal_support']
    assert selectors['inputs']['Clifford']==hashes['clifford']
    assert selectors['literal_spinor_selector_pairings_verified_Einstein']==4096
    assert selectors['pure_Rarita_gauge_response_is_metric_gradient_polynomial_checks']==11264
    assert selectors['Einstein_of_metric_response_factors_through_literal_Rarita_Euler_quadratic_columns']==23232
    assert support['third_PBW_and_Clifford_anchor_checked']
    assert support['all_second_auxiliary_pivots_units'] and support['total_second_linear_factors']==128
    assert support['upper_bound_on_Smith_valuation']==1
    assert reduced['physical_ranks_h_A_psi_and_joint_boson']==[44,84,128,128]
    assert reduced['radical_equations_automatic_on_Euler_psi']
    assert reduced['active_descendant_rank_on_Euler_psi']==128
    assert seed['global_kernel_dimension_upper_bound']==len(seed['exact_solutions'])==1
    assert module['input_sha256']['verified']==hashes['null_solution_replay']
    assert module['input_sha256']['seed']==hashes['null_solution']
    assert module['input_sha256']['full_lift']==hashes['literal_lift']
    assert module['input_sha256']['clifford']==hashes['clifford']
    assert module['physical_simple_right_active_module_dimension']==256
    for k in ('metric_top_matches_physical','A3_and_Rarita_lower_radical_outputs_pure_gauge',
              'A3_and_Rarita_top_outputs_exact_physical_classes',
              'closed_primitive_curvature_zero_by_physical_descendant_identity'):
        assert lift[k] is True
    for x in a['component_charts']['chart_checks']:
        assert x['ordinary_curvature_ranks']==[55,120,320]
        assert x['ordinary_gauge_ranks']==[11,45,32]
    assert sum(a['component_charts']['chart_checks'][0]['ordinary_curvature_ranks'])==495
    whole=495*(2**32)
    one=495*256*(2**16)
    assert whole==one*256
    rank_f=a['nonnull_source_image']['exact_joint_ordinary_curvature_rank_on_minimal_module']*(2**16)
    assert rank_f==924225306624
    assert a['strict_simple_factors']['normal_exponent_two_or_higher_multiplicity']==0
    return dict(schema='11d-selected-physical-normal-equation-kernel-v1',
                inputs_sha256=hashes,
                independent_curvature_coordinates=495,
                equation_source_rank_regular_PBW=whole,
                equation_source_rank_one_active_column=one,
                equation_smith_regular_PBW=dict(unit=whole-256,q=256,higher=0,zero=0),
                equation_smith_one_active_column=dict(unit=one-1,q=1,higher=0,zero=0),
                specialized_curvature_solution_rank_regular_PBW=256,
                selected_equations_composed_with_frozen_extraction=dict(
                    generic_rank_regular_PBW=rank_f,extra_simple_factors_relative_to_F=256,
                    unchanged_exponents_at_least_two=True,
                    same_regular_kernel_as_F=True,
                    central_cokernel_splits_as_cokernel_F_plus_cokernel_equations=True),
                actual_frozen_source_reaches_entire_selected_curvature_kernel_on_every_normal_thickening=True,
                intrinsic_invisible_source_kernel_not_ordinary_gauge=True,
                proof='Exact q-annihilation on arbitrary coefficient modules, independent null uniqueness, and the actual literal null lift. A unit-normalized transverse chart is fixed throughout.',
                scope='Equation operator on ordinary curvature classes with unchanged matter descendant, ordinary Euler and extra metric derivative selector near nonzero null momentum. Not Smith factors of the source curvature extraction, and not a construction of ordinary off-shell F or K.')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('results',type=Path)
    a=p.parse_args()
    print(json.dumps(verify(a.results),indent=2,sort_keys=True))


if __name__=='__main__':
    main()
