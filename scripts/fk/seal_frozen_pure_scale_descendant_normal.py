#!/usr/bin/env python3
"""Independently check the representation and input gates of the scale kernel."""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from math import prod
from pathlib import Path

from verify_physical_flat_normal_carrier_bound import orbit_weights, powers, tensor, vector_weights


def char_invariant(chi):
    """Weyl denominator constant term for invariant multiplicity in B4."""
    rho = (7, 5, 3, 1)
    count = 0
    for w in permutations(range(4)):
        parity = (-1)**sum(w[i] > w[j] for i,j in combinations(range(4),2))
        for s in product((-1,1), repeat=4):
            wt = tuple(rho[i] - s[i]*rho[w[i]] for i in range(4))
            count += parity*prod(s)*chi[wt]
    return count


def characters():
    v = vector_weights(4, True)
    r = orbit_weights(4)
    zero = (0,)*4
    pure = Counter({zero:1})
    v44 = powers(v,2,True)-pure
    v84 = powers(v,3)
    v128 = tensor(v,r)-Counter(r)
    active = v44+v84+v128
    assert char_invariant(pure) == 1
    assert [sum(a.values()) for a in (v44,v84,v128)] == [44,84,128]
    out = {}
    for d in (15,16):
        ext = powers(r,d)
        assert ext == (Counter(r) if d == 15 else pure)
        carrier = tensor(list(ext.elements()),list(active.elements()))
        n = char_invariant(carrier)
        assert n == 0 and sum(carrier.values()) == (4096 if d == 15 else 256)
        out[d] = dict(dimension=sum(carrier.values()), transverse_invariants=n,
                      zero_weight_space_not_invariant_multiplicity=carrier[zero])
    return out


def main():
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument('root',type=Path)
    a.add_argument('out',type=Path)
    p = a.parse_args()
    r = p.root
    t = r/'physical-fk-unchanged-descendant-prolongation-20261119'
    d = r/'physical-dual-typed-first-local-gauge-20261119'
    s = r/'post-hook-physical-x5-full-joint-77-20261119/B5-10001-correction' / (
        'ordinary-null-weyl-77/full-direct-joint-77/no-arbitrary-scale-completion')
    files = dict(arbitrary_scale=r/'physical-fk-corrected-77-arbitrary-scale-normal-20261120/sealed.json',
                 factors=r/'physical-fk-corrected-77-normal-smith-20261119/sealed.json',
                 scale_null_kernel=s/'exact-scale-matter-kernel.json',
                 scale_potential=d/'frozen-null-literal-scale-potential-socle-injectivity.json',
                 strict_curls=d/'frozen-strict-normal-elementary-divisors.json',
                 null_matter=t/'reduced-null-minimal-module.json',
                 null_matter_replay=t/'reduced-null-physical-module-verification-v2.json',
                 matter_normal=t/'null-thickness-smith-v2-20261119.json',
                 active_carrier=r/'physical-fk-flat-normal-carrier-bound-20261120/sealed.json',
                 normal_rotations=d/'frozen-selected-physical-fourform-normal-gate-20261119/Spin9-covariance.json',
                 scalar_source=r/'physical-fk-scalar-source-origin-20261119/sealed.json')
    inp = {k:sha256(f.read_bytes()).hexdigest() for k,f in files.items()}
    j = {k:json.loads(f.read_bytes()) for k,f in files.items()}
    arcs = j['arbitrary_scale']['input_sha256']
    for k,v in (('factors','factors'), ('scale_null_kernel','scale_curvature_kernel'),
                ('scale_potential','scale_potential'), ('strict_curls','strict_curls'),
                ('matter_normal','mass_support'), ('null_matter_replay','radical')):
        assert inp[k] == arcs[v]
    assert not j['arbitrary_scale']['ordinary_descent_plus_unchanged_descendant_nonzero_frame_survivor']
    assert j['arbitrary_scale']['zeroth_scale_minimum_radical_degree'] == 15
    assert j['factors']['input_sha256']['source_gauge_module'] == inp['scalar_source']
    einstein = j['factors']['smooth_normal_full_physical_operator_test']
    assert einstein['conformal_extra_scale_Einstein_normal_component'] == ['9']*3
    assert einstein['arbitrary_scale_forced_to_canonical_by_Einstein']
    assert j['scale_potential']['exact_socle_rank_per_minimal_column'] == 256
    sk = j['scale_null_kernel']
    assert sk['G4_and_Rarita_grade_15_dimension_per_active_copy'] == 0
    assert sk['all_256_active_indices_are_free_in_top_radical_grade_per_active_copy']
    assert sk['full_regular_algebra_G4_and_Rarita_kernel_dimension'] == 2**16
    assert j['strict_curls']['normal_exponent_two_or_higher_multiplicity'] == 0
    assert j['matter_normal']['upper_bound_on_Smith_valuation'] == 1
    q = j['null_matter']
    assert q['global_kernel_dimension_upper_bound'] == len(q['exact_solutions']) == 1
    verify = j['null_matter_replay']
    assert verify['radical_equations_automatic_on_Euler_psi']
    assert verify['active_descendant_rank_on_Euler_psi'] == 128
    assert verify['sha256']['reduced-null-minimal-module.json'] == inp['null_matter']
    assert len(j['normal_rotations']['rotations']) == 36
    assert j['active_carrier']['selected_simple_dimension'] == 256
    assert j['active_carrier']['inputs']['transverse_covariance'] == inp['normal_rotations']
    counts = characters()
    all_columns = 77+32*2**32
    joint_simple = 4+2**16
    out = dict(schema='11d-frozen-pure-scale-descendant-normal-kernel-v1',
               input_sha256=inp, scale_residue_carrier_character=counts,
               reduced_matter_solution_singlets_per_minimal_active_column=1,
               pure_scale_kernel_radical_degrees=[16],
               pure_scale_normal_factors_regular_PBW={
                   'unit':2**32-2**16,'q':2**16,'higher':0,'zero':0},
               pure_scale_normal_factors_per_minimal_active_column={
                   'unit':2**24-256,'q':256,'higher':0,'zero':0},
               pure_scale_descendant_kernel_on_any_normal_coefficient_module='Ann(q) tensored with the reduced top radical sector',
               pure_scale_matter_curvature_image=[0,0],
               ordinary_descent_plus_descendant_local_scale='q-annihilated top radical multiplier through the split scalar source quotient',
               joint_normal_factors_for_77_and_full_32_PBW_scale_entries={
                   'domain_columns':all_columns, 'unit':all_columns-joint_simple,
                   'q':joint_simple,'higher':0,'zero':0},
               full_physical_operator_survives_Einstein=False,
               scope='Smooth normal line and fixed corrected coefficient family. Full ordinary gauge source lift, origin-only nonnormal jets and canonical cubic diagnostic not supplied.')
    p.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    print('Only top-radical pure scale remains; 65,536 simple normal factors, no matter curvature.')


if __name__ == '__main__':
    main()
