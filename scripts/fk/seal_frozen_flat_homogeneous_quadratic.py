#!/usr/bin/env python3
"""Join the exact pure-grade images used by the homogeneous ray argument."""

import argparse
from pathlib import Path

from run_frozen_flat_top_leading import load,put,sh


def seal(base, ray, out):
    r=load(ray)
    assert r['scale_checks']==[1,2,-3] and r['literal_reduction_checks_per_scale']==1440
    assert r['exact_ray_identity_and_active_projector_verified']
    socle=base/'frozen-flat-A3-null-socle.json'
    assert load(socle)['fixture_sha256']==r['fixture_sha256']
    p27=base/'frozen-flat27-quadratic-target-20261120/exact.json'
    p28=base/'frozen-flat28-quadratic-target-20261120/classification.json'
    e28=p28.parent/'degree4-exact/sealed.json'
    p29=base/'frozen-flat29-quadratic-target-20261120/classification.json'
    d29=p29.parent/'degree3-exact'
    e29=d29/'literal-factored-exact.json'
    k29=d29/'signed-root-verifier.json'
    t29=d29/'donor-rows.json'
    p30=base/'frozen-flat30-quadratic-target-20261119/quadratic.json'
    e30=base/'frozen-flat30-quadratic-complete-exact-20261120/sealed.json'
    e31=base/'frozen-flat31-quadratic-threeform-spinor-20261119/sealed.json'
    p31=e31.with_name('quadratic.json')
    e32=base/'frozen-flat-top-volume-gauge-20261119/all-bands/exact-bands-witness.json'
    a27,x28,x29,y29,z29,x30,x31,x32=map(load,(p27,e28,e29,k29,t29,e30,e31,e32))

    assert a27['PBW_degree']==27 and a27['checked_dominant_sectors']==35
    assert a27['strict_quadratic_dimension']==0 and a27['momentum_degree']==2
    assert set(a27['field_rank_receipts_sha256'])=={'257','269'}
    assert a27['fixture_sha256']==load(p28)['fixture_sha256']==load(p29)['fixture_sha256']==load(p30)['fixture_sha256']
    assert x28['pure_target_exterior_degree']==28 and x28['pure_target_momentum_degree']==2
    assert x28['input_sha256']['classification']==sh(p28)
    assert x28['exact_highest_seed_witness'] and x28['exact_three_form_prescribed_and_quotient_metric_zero']
    assert x28['irreducible_target_dimension']==load(p28)['strict_quadratic_dimension']==182182
    assert x28['full_literal_equation_count']==621944 and x28['full_root_equation_count']==5225544
    assert load(p29)['PBW_degree']==29 and load(p29)['strict_quadratic_dimension']==128128
    assert y29['all_signed_roots_verified'] and y29['earlier_exact_source_verified']
    assert all(not v['nonzero_real_residuals'] and not v['nonzero_imag_residuals']
               for v in y29['signed_root_checks'].values())
    assert x29['characteristic_zero_lift_verified'] and x29['literal_nonzero_residual_rows']==0
    assert x29['literal_A3_failed_rows']==x29['literal_metric_failed_rows']==[]
    assert x29['root_receipt_sha256']==sh(k29) and x29['candidate_sha256']==y29['candidate_sha256']
    assert x29['typed_total_rows']==509964
    assert z29['rows_checked']==x29['weighted_literal_A3_rows']==207784
    assert z29['all_rows_and_donor_values_match']
    assert z29['literal_stage_sha256']==x29['literal_stage_sha256']
    assert x30['PBW_degree']==30 and x30['momentum_degree']==2 and x30['characteristic']=='zero'
    assert x30['target_classification_sha256']==sh(p30)
    assert x30['target_and_image_dimension']==load(p30)['strict_quadratic_dimension']==31461
    assert {q['dimension']:q['exact_literal_rows'] for q in x30['lifts']}=={1:27624,7865:333554,23595:255127}
    assert x31['PBW_degree']==31 and x31['target_classification_sha256']==sh(p31)
    assert x31['momentum_degrees_covered']==[0,1,2] and x31['target_and_image_dimensions']==[0,0,3552]
    for dim,rel,rows in [(32,'frozen-flat-spinor31-corrected-lift-20261119',20416),
                         (3520,'frozen-flat31-quadratic-threeform-spinor-20261119',93690)]:
        f=base/rel/'full/spinor-exact-witness.json'
        v=load(f)
        assert sh(f)==x31['exact_lifts'][str(dim)]['input_sha256'][f.name]
        assert v['all_residuals_zero'] and v['rows']==rows and not v['failing_rows']
    assert x32['all_residuals_zero'] and x32['failing_rows']==[] and x32['mod257_full_matrix_parity']
    assert (x32['rows'],x32['A3_rows'],x32['metric_rows'])==(15092,7010,8082)
    for path,digest in x32['input_sha256'].items():
        assert sh(e32.with_name(path))==digest
    dims={28:182182,29:128128,30:31461,31:3552,32:165}
    assert sum(dims.values())==345488
    all_inputs=(socle,p27,p28,e28,p29,e29,k29,t29,p30,e30,p31,e31,e32)
    put(out,dict(schema='11d-frozen-polynomial-shell-homogeneous-quadratic-strict-flat-image-v1',
        momentum_degrees=[0,1,2],target_and_image_dimensions=[0,0,345488],
        quadratic_dimensions_by_exterior_degree=dims,zero_quadratic_exterior_degrees=list(range(28)),
        proof_requires_homogeneous_momentum=True,inhomogeneous_momentum_claim=False,
        ordinary_quotient_metric_zero_for_all_generators=True,independent_off_shell_K_claim=False,
        source_receipts_sha256={str(p.relative_to(base)):sh(p) for p in all_inputs},
        literal_ray_controls_sha256=sh(ray)))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('base','ray','out'):
        p.add_argument(k,type=Path)
    seal(**vars(p.parse_args()))
