#!/usr/bin/env python3
"""Bind the exact ingredients of the arbitrary-scale smooth-normal exclusion."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path


def h(p):
    return sha256(p.read_bytes()).hexdigest()


def filtration(start, max_left_steps=32):
    # A left insertion never lowers the input radical degree. An active
    # contraction need not gain valuation. Removing one radical input leg
    # by anticommutation always gains one normal valuation.
    states = {(0, d) for d in start}
    reached = set(states)
    for _ in range(max_left_steps):
        out = set()
        for q, d in states:
            out.add((q, d))
            if d < 16:
                out.add((q, d+1))
            if d and not q:
                out.add((1, d-1))
        states = out
        reached |= out
    return {order: sorted(d for q,d in reached if q == order) for order in (0,1)}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('root', type=Path)
    p.add_argument('output', type=Path)
    a = p.parse_args()
    r = a.root
    fix = r/'post-hook-physical-x5-full-joint-77-20261119/B5-10001-correction'
    direct = fix/'ordinary-null-weyl-77'
    f = direct/'full-direct-joint-77/no-arbitrary-scale-completion'
    t = r/'physical-fk-unchanged-descendant-prolongation-20261119'
    dual = r/'physical-dual-typed-first-local-gauge-20261119'
    fs = dict(factors=r/'physical-fk-corrected-77-normal-smith-20261119/sealed.json',
              witness=f/'sealed.json', Hessian=f/'scale-hessian.json',
              Hessian_second=f/'scale-hessian-second-prime.json', G=f/'G4-scale-rows.json',
              R=direct/'matter/compensated-rarita-stage/scale.json',
              scale_curvature_kernel=f/'exact-scale-matter-kernel.json',
              scale_potential=dual/'frozen-null-literal-scale-potential-socle-injectivity.json',
              strict_curls=dual/'frozen-strict-normal-elementary-divisors.json',
              Euler=t/'null-euler-verifier.json',
              radical=t/'reduced-null-physical-module-verification-v2.json',
              mass_support=t/'null-thickness-smith-v2-20261119.json')
    sha = {k: h(v) for k,v in fs.items()}
    data = {k: json.loads(v.read_bytes()) for k,v in fs.items()}
    n, w, s = (data[k] for k in ('factors','witness','scale_potential'))
    for k, ell in (('literal_frame_no_scale','witness'), ('scale_hessian','Hessian'),
                   ('scale_joint_kernel','scale_curvature_kernel'), ('null_euler','Euler'),
                   ('radical_rhs','radical')):
        assert n['input_sha256'][k] == sha[ell]
    assert n['smooth_normal_ordinary_descent'] == {'unit':72, 'q':4, 'zero_input_factors':1}
    assert n['construction']['trace_source_columns'] == [15,17,19,21]
    assert w['frame_four_form_zero_on_pinned_null_fibre']
    assert w['kernel_basis'] == [n['construction']['global_ordinary_kernel_vector']]
    mask = w['frame_Rarita_witness']['key']
    coef = Fraction(w['frame_Rarita_witness']['coefficient'])
    degree = (mask >> 16).bit_count()
    assert coef == Fraction(2816,3) and degree == w['frame_Rarita_witness_radical_degree'] == 10
    assert s['exact_socle_rank_per_minimal_column'] == s['basis_active_dimension'] == 256
    assert len(s['results']) == 2 and all(x['rank'] == x['columns'] == 256 for x in s['results'])
    assert s['inputs']['joint_curvature_kernel'] == sha['scale_curvature_kernel']
    assert data['scale_curvature_kernel']['G4_and_Rarita_grade_15_dimension_per_active_copy'] == 0
    assert data['scale_curvature_kernel']['all_256_active_indices_are_free_in_top_radical_grade_per_active_copy']
    for k in ('Hessian','Hessian_second'):
        x = data[k]
        assert x['input_hashes']['G4'] == sha['G'] and x['input_hashes']['Rarita'] == sha['R']
        assert x['strictly_transverse_four_form_test_rows'] == 84
        assert x['antisymmetric_prolongation_rank'] == x['first_prolongation_columns'] == 144
        assert x['G4_zero_forces_every_pair_of_radical_derivatives_to_kill_scale']
    assert data['Hessian']['prime'] != data['Hessian_second']['prime']
    g, rp = data['G'], data['R']
    assert g['strict_A3_plan_sha256'] == rp['strict_A3_plan_sha256'] == s['inputs']['plan']
    transverse = [(m,x,y) for m,x,y,*_ in g['terms'] if not (m & 3)]
    assert len({m for m,_,_ in transverse}) == 84
    assert all(0 <= x < 16 <= y < 32 for _, x,y in transverse)
    assert len(rp['probes'][0]) == 228
    for code,*_ in rp['probes'][0]:
        labels = [((code >> j) & 63)-1 for j in (0,6,12)]
        assert code >> 18 == 0 and all(0 <= j < 32 for j in labels) and any(j >= 16 for j in labels)
    assert data['Euler']['psi_image_dimension'] == data['radical']['active_descendant_rank_on_Euler_psi'] == 128
    assert data['radical']['radical_equations_automatic_on_Euler_psi']
    assert data['strict_curls']['normal_exponent_two_or_higher_multiplicity'] == 0
    assert data['strict_curls']['all_normal_thickness_flat_potentials_supported_in_last_normal_layer']
    assert data['mass_support']['upper_bound_on_Smith_valuation'] == 1
    assert data['mass_support']['all_second_auxiliary_pivots_units']
    assert data['mass_support']['total_second_linear_factors'] == 128

    # Null descendant at order zero: induced curvatures have radical degree 16,
    # so the mixed transverse rows of degree d+1 vanish for every d<=14.
    zeroth_scale_min = 15
    states = filtration(range(zeroth_scale_min,17))
    assert states == {0:[15,16],1:[14,15,16]}
    cutoff = min(states[1])
    quotient_socle = cutoff-1
    # In A_0/J^14 the common radical annihilator is degree 13. The
    # transverse rows thus force the next scale to have d>=12.
    next_scale_min = quotient_socle-1
    assert degree < next_scale_min+1 == quotient_socle
    receipt = dict(schema='11d-frozen-corrected-77-arbitrary-scale-normal-exclusion-v1',
        input_sha256=sha, line=n['construction']['global_ordinary_kernel_vector'],
        independent_readout={'frame_witness_coefficient':str(coef), 'frame_witness_mask':hex(mask),
                             'frame_witness_radical_degree':degree,
                             'transverse_scale_rows':84, 'transverse_scale_ordered_words':len(transverse),
                             'Hessian_rank':144, 'first_scale_Rarita_words_with_radical':228},
        potential_pair_injective_mod_q=True,
        q_power_annihilating_pair_after_descendant=2,
        zeroth_scale_minimum_radical_degree=zeroth_scale_min,
        first_normal_spill_radical_degrees=states[1],
        null_truncated_radical_annihilator_degree=quotient_socle,
        first_order_scale_minimum_radical_degree=next_scale_min,
        ordinary_descent_plus_unchanged_descendant_nonzero_frame_survivor=False,
        scope='Arbitrary independent regular scale, all central modules on a fixed smooth normal line. Excludes the frame after ordinary scalar-preserving descent, without imposing Einstein. Does not classify the zero-frame pure scale kernel or origin-only nonnormal jets.')
    a.output.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print('First normal scale spill starts at radical 14; protected frame witness is at radical 10.')


if __name__ == '__main__':
    main()
