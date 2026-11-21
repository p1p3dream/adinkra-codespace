#!/usr/bin/env python3
"""Join the exact scale-potential injection to the unchanged-descendant obstruction."""
import argparse
import json
from pathlib import Path

from run_g27_cartan_stonkbot import publish
from verify_descendant_prolongation_certificate import sha


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('results',type=Path);p.add_argument('output',type=Path)
    a=p.parse_args()
    d=a.results/'physical-dual-typed-first-local-gauge-20261119'
    q=a.results/'post-hook-physical-x5-full-joint-77-20261119'/'B5-10001-correction'/      'ordinary-null-weyl-77'/'full-direct-joint-77'
    t=a.results/'physical-fk-unchanged-descendant-prolongation-20261119'
    f={'scalar_top_potential':d/'frozen-null-literal-scale-potential-socle-injectivity.json',
       'scalar_top_GPU':d/'frozen-null-literal-scale-potential-socle-GPU.jsonl',
       'scalar_null_Curvature_kernel':q/'no-arbitrary-scale-completion'/'exact-scale-matter-kernel.json',
       'no_regular_scale':q/'no-arbitrary-scale-completion'/'sealed.json',
       'generic_76':q/'generic-trace-deflation'/'generic-rank-76.json',
       'nonnull_descendant':t/'timelike-verifier.json',
       'strict_potential_to_matter_injective':d/'frozen-flat-A3-timelike-gram.json'}
    R={k:json.loads(x.read_bytes()) for k,x in f.items() if k!='scalar_top_GPU'}
    X=R['scalar_top_potential']
    K=R['scalar_null_Curvature_kernel']
    B=R['no_regular_scale']
    N=R['nonnull_descendant']
    assert X['inputs']['joint_curvature_kernel']==sha(f['scalar_null_Curvature_kernel'])
    assert X['exact_socle_rank_per_minimal_column']==256
    assert K['radical_Hessian_zero'] and K['G4_and_Rarita_grade_15_dimension_per_active_copy']==0
    assert K['all_256_active_indices_are_free_in_top_radical_grade_per_active_copy']
    assert K['full_regular_algebra_G4_and_Rarita_kernel_dimension']==65536
    assert B['no_scalar_completion_satisfies_unchanged_descendant'] and B['frame_four_form_zero_on_pinned_null_fibre']
    assert B['frame_Rarita_witness']['coefficient']=='2816/3' and B['frame_Rarita_witness_radical_degree']==10
    assert R['generic_76']['generic_ordinary_joint_rank_lower_bound_on_constant_family']==76
    assert R['generic_76']['possible_generic_joint_nullity_upper_bound']==1
    assert R['strict_potential_to_matter_injective']['kernel_on_timelike_fibre']==0
    assert N['second_rows']==168960
    gpu=[json.loads(line) for line in f['scalar_top_GPU'].read_text().splitlines()]
    assert [(w['prime'],w['rows'],w['columns'],w['rank']) for w in gpu]==[(257,18432,256,256),(509,18432,256,256)]
    out={'schema':'11d-frozen-77-rational-scale-saturation-and-obstruction-v1',
         'strict_scale_A3_null_top_rank_per_minimal_active_column':256,
         'strict_scale_A3_full_regular_null_fibre_kernel_dimension':0,
         'strict_scale_A3_full_column_rank_at_pinned_nonzero_null_fibre':True,
         'consequence_of_full_column_rank':'A local unit minor forces rational scalar coefficients to be regular at the reference null point whenever their literal A3 output is regular there.',
         'rational_dressings_of_the_surviving_line_are_excluded':True,
         'fixed_rational_77_family_with_scalar_preserving_descent_and_unchanged_physical_descendant_joint_kernel_dimension':0,
         'assumptions':['Fixed 77 corrected covariant homogeneous frame operators.',
                        'Ordinary scalar-preserving gauge descent is required.',
                        'Literal strict H and scale extractions and the unchanged descendant.',
                        'Arbitrary rational functions of the central momenta are allowed as coefficients, not independent new derivative covariants.'],
         'inputs':{k:sha(x) for k,x in f.items()},
         'scope':'No rational or polynomial scale repair of the fixed-family line; no conclusion for a different extraction, descendant or source.'}
    publish(a.output,out)
    print(out['schema'])


if __name__=='__main__':
    main()
