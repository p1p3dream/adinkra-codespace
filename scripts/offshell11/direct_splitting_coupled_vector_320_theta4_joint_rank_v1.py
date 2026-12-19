#!/usr/bin/env python3
"""Rank the complete theta4 leading image of the coupled 320 parent."""

import gzip
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_theta4_separator_v1 as vector
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta4_lowering as old_lower
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_type768_physical_source as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = vector.BASE
OUT = BASE / 'coupled_vector_320_theta4_joint_rank_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build():
    phase = json.loads((ROOT / 'docs/11d-offshell-work/P06/'
                        'actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())[
                        'abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    actions = {}
    for ext in itertools.combinations(range(11), 4):
        _, U = jet.matrices(gamma, c, metric, ext)
        actions[ext] = [[(a, alpha, complex(U[a][alpha, beta]))
                         for a in range(11) for alpha in range(32)
                         if U[a][alpha, beta]]
                        for beta in range(32)]
    with gzip.open(old_lower.PAYLOAD, 'rt') as handle:
        payload = json.load(handle)['modules']
    receipt = json.loads(old_lower.OUT.read_text())
    old_images = []
    old_labels = []
    for branch in old.LABELS:
        label = branch[:2] if branch.startswith('84') else branch
        length = old_lower.LENGTHS[label]
        exts = list(itertools.combinations(range(9), length))
        transformed = {ext: old.vector_transport(ext, branch) for ext in exts}
        for j, (k, copy) in enumerate(receipt['modules'][label]['copy_labels']):
            source = old.source_column([row[j] for row in payload[label]],
                                       exts, transformed, spinor)
            old_images.append(old.projected_derivative(source, actions,
                                                       dual_gamma, metric))
            old_labels.append([branch, k, copy])
    assert len(old_images) == 30
    vector_actions = {a: [[(a, alpha, complex(c[alpha, beta]))
                           for alpha in range(32) if c[alpha, beta]]
                          for beta in range(32)] for a in range(11)}
    modules = json.loads(vector.HIGHEST.read_text())['modules']['4']
    seeds = []
    new_labels = []
    for k in range(5):
        for copy, seed in enumerate(modules[str(k)]['vector9']['basis']):
            seeds.append({(tuple(rad), tuple(act)): Fraction(value)
                          for rad, act, value in seed})
            new_labels.append(['vector9', k, copy])
    records, dependent = vector.descend_vector(seeds)
    transformed = {(i,): {2+axis: coefficient
                          for axis, coefficient in adapter.vector_numerators(i)}
                   for i in range(9)}
    new_sources = [old.source_column([row[j] for row in records],
                                     [(i,) for i in range(9)],
                                     transformed, spinor)
                   for j in range(4)]
    for k in range(5):
        for copy, seed in enumerate(modules[str(k)]['scalar']['basis']):
            one = [[[rad, act, value, 1] for rad, act, value in seed]]
            for leg in (0, 1):
                new_sources.append(old.source_column(one, [()],
                                                     {(): {leg: 1}}, spinor))
                new_labels.append(['scalar', k, copy, leg])
    assert len(new_sources) == len(new_labels) == 8
    new_images = [old.projected_derivative(source, vector_actions,
                                           dual_gamma, metric)
                  for source in new_sources]
    return old_images, new_images, old_labels, new_labels, dependent


def root_minus_one(prime):
    assert prime % 4 == 1
    for base in range(2, prime):
        root = pow(base, (prime-1)//4, prime)
        if root*root % prime == prime-1:
            return root
    raise AssertionError('missing square root of -1')


def rank_gaussian(columns, prime, root):
    basis = {}
    selected = []
    for j, column in enumerate(columns):
        v = {key: (pair[0]+root*pair[1]) % prime
             for key, pair in column.items()
             if (pair[0]+root*pair[1]) % prime}
        while v:
            pivot = min(v)
            prior = basis.get(pivot)
            if prior is None:
                scale = pow(v[pivot], -1, prime)
                basis[pivot] = {key: value*scale % prime
                                for key, value in v.items()}
                selected.append(j)
                break
            factor = v[pivot]
            v = {key: (v.get(key, 0)-factor*prior.get(key, 0)) % prime
                 for key in set(v)|set(prior)}
            v = {key: value for key, value in v.items() if value}
    return len(basis), selected, sorted(basis)


def main():
    assert not OUT.exists()
    old_images, new_images, old_labels, new_labels, dependent = build()
    all_images = old_images+new_images
    root = root_minus_one(65521)
    root_other = root_minus_one(65537)
    rank_old, _, _ = rank_gaussian(old_images, 65521, root)
    rank_vector, _, _ = rank_gaussian(new_images, 65521, root)
    rank_joint, selected, pivot_rows = rank_gaussian(all_images, 65521, root)
    rank_joint_other, _, _ = rank_gaussian(all_images, 65537, root_other)
    real_stacked_rank = old.rank_mod(all_images, 65521)[0]
    print('complex ranks', rank_old, rank_vector, rank_joint,
          rank_joint_other, 'real-stacked', real_stacked_rank, flush=True)
    print('incremental', [(new_labels[i], rank_gaussian(old_images+new_images[:i+1],
                                                      65521, root)[0])
                          for i in range(len(new_images))], flush=True)
    assert rank_old == 25 and rank_vector == 8
    assert rank_joint == rank_joint_other == 28
    assert len(selected) == 28
    assert len(pivot_rows) == 28
    minor = [[(lambda pair: (pair[0]+root*pair[1]) % 65521)(
              all_images[j].get(key, (0, 0)))
              for j in selected] for key in pivot_rows]
    determinant = old.determinant_mod(minor, 65521)
    assert determinant != 0
    report = {
        'schema': 'direct-splitting-coupled-vector-320-theta4-joint-rank-v1',
        'passed': True,
        'fourform_channels': len(old_images),
        'vector_channels': len(new_images),
        'old_fourform_rank': rank_old,
        'vector_rank': rank_vector,
        'joint_rank_at_two_primes': {'65521': rank_joint,
                                     '65537': rank_joint_other},
        'real_imag_stacked_rank_at_65521': real_stacked_rank,
        'gaussian_i_mod_65521': root,
        'spin9_target_invariant_capacity': 28,
        'characteristic_zero_joint_rank': 28,
        'intersection_dimension': rank_old+rank_vector-rank_joint,
        'joint_kernel_dimension': len(all_images)-rank_joint,
        'selected_column_ids': selected,
        'selected_column_labels': [(old_labels+new_labels)[i] for i in selected],
        'minor_rows': [[list(key[2]), key[0], key[1]]
                       for key in pivot_rows],
        'minor_determinant_mod_65521': determinant,
        'vector_lowering_dependent_paths_checked': dependent,
        'bindings': {str(p.relative_to(ROOT)): sha(p)
                     for p in (old.OUT, old_lower.PAYLOAD, vector.HIGHEST,
                               BASE/'coupled_vector_320_theta4_leading_rank_v1.json',
                               Path(__file__))},
        'boundary': ('The coupled theta4 leading image fills the 28-dimensional '
                     'Spin(9)-invariant target at this fixed null momentum. '
                     'This is not a first-momentum lift or scalar-positive '
                     'witness; the source kernel and scalar reading need an '
                     'exact solve.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'rank': rank_joint, 'intersection': report['intersection_dimension'],
                      'determinant_mod_65521': determinant}))


if __name__ == '__main__':
    main()
