#!/usr/bin/env python3
"""Selected exact-coordinate joint rank of old and vector theta6 corrections."""

import gzip
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_theta4_separator_v2 as vector
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta6_image_residue1_v1 as sextic
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_type768_physical_source as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
HIGHEST = BASE / 'coupled_vector_320_theta6_highest_v1.json'
OUT = BASE / 'coupled_vector_320_theta6_joint_rank_residue1_v1.json'
PAYLOAD = BASE / 'coupled_vector_320_theta6_selected_columns_residue1_v1.json.gz'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def selected_image(source, actions):
    out = defaultdict(complex)
    records = 0
    for (ext, mask), value in source.items():
        remaining = mask
        while remaining:
            bit = remaining & -remaining
            beta = bit.bit_length()-1
            remaining ^= bit
            orientation = -1 if (mask & (bit-1)).bit_count() & 1 else 1
            target = mask ^ bit
            for a, alpha, coefficient in actions[ext][beta]:
                records += 1
                if sextic.selected(a, alpha, target):
                    out[(a, alpha, target)] += value * orientation * coefficient
    return {key: old.gaussian(value) for key, value in out.items() if value}, records


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    highest = json.loads(HIGHEST.read_text())
    assert highest['passed'] and highest['physical_source_channels'] == 14
    modules = highest['modules']
    phase = json.loads((ROOT / 'docs/11d-offshell-work/P06/'
                        'actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())[
                        'abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    actions = {}
    for ext in range(11):
        raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        raw[ext] = c.astype(complex)
        projected, _ = jet.project(raw, dual_gamma, metric)
        actions[ext] = [[(a, alpha, complex(projected[a][alpha, beta]))
                         for a in range(11) for alpha in range(32)
                         if projected[a][alpha, beta]] for beta in range(32)]
    seeds = []
    labels = []
    for k in range(1, 6):
        for copy, seed in enumerate(modules[str(k)]['vector9']['basis']):
            seeds.append({(tuple(rad), tuple(act)): Fraction(value)
                          for rad, act, value in seed})
            labels.append(['vector9', k, copy])
    assert len(seeds) == 10
    records, dependent = vector.descend_vector(seeds)
    transformed = {(i,): {2+axis: coefficient
                          for axis, coefficient in adapter.vector_numerators(i)}
                   for i in range(9)}
    sources = [old.source_column([row[j] for row in records],
                                 [(i,) for i in range(9)], transformed, spinor)
               for j in range(10)]
    for copy, seed in enumerate(modules['3']['scalar']['basis']):
        one = [[[rad, act, value, 1] for rad, act, value in seed]]
        for leg in (0, 1):
            sources.append(old.source_column(one, [()], {(): {leg: 1}}, spinor))
            labels.append(['scalar', 3, copy, leg])
    assert len(sources) == len(labels) == 14
    images = []
    action_records = []
    for j, source in enumerate(sources):
        image, count = selected_image(source, actions)
        images.append(image)
        action_records.append(count)
        print('vector column', j, labels[j], 'source', len(source),
              'selected', len(image), flush=True)
    with gzip.open(sextic.SELECTED_PAYLOAD, 'rt') as handle:
        data = json.load(handle)
    old_images = [{(a, alpha, mask): (re, im)
                   for a, alpha, mask, re, im in rows}
                  for rows in data['columns']]
    assert len(old_images) == 105
    ranks = {}
    for prime in (65521, 65537):
        old_rank = sextic.rank_with_pivots(old_images, prime)[0]
        vector_rank = sextic.rank_with_pivots(images, prime)[0]
        joint_rank, pivots, chosen = sextic.rank_with_pivots(
            old_images + images, prime)
        ranks[str(prime)] = {'old': old_rank, 'vector': vector_rank,
                             'joint': joint_rank,
                             'selected_column_ids': chosen,
                             'pivot_count': len(pivots)}
        print('rank', prime, old_rank, vector_rank, joint_rank, flush=True)
    payload = {'schema': 'coupled-vector-320-theta6-selected-columns-residue1-v1',
               'labels': labels,
               'columns': [[[a, alpha, mask, re, im]
                            for (a, alpha, mask), (re, im) in sorted(image.items())]
                           for image in images]}
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps(payload, separators=(',', ':')).encode())
    report = {
        'schema': 'direct-splitting-coupled-vector-320-theta6-joint-rank-residue1-v1',
        'passed': all(row['old'] == 82 and row['joint'] <= 88
                      for row in ranks.values()),
        'old_fourform_channels': len(old_images),
        'new_vector_channels': len(images),
        'target_spin9_invariant_capacity': 88,
        'two_prime_ranks': ranks,
        'vector_column_labels': labels,
        'vector_source_support': [len(x) for x in sources],
        'vector_selected_image_support': [len(x) for x in images],
        'vector_forward_action_records': action_records,
        'vector_lowering_dependent_paths_checked': dependent,
        'payload': str(PAYLOAD.relative_to(ROOT)),
        'payload_sha256': sha(PAYLOAD),
        'bindings': {str(p.relative_to(ROOT)): sha(p) for p in
                     (HIGHEST, sextic.OUT, sextic.SELECTED_PAYLOAD,
                      Path(__file__))},
        'boundary': ('Joint rank on the independent residue-one one-in-32 '
                     'target sample. A rank 88 would certify the entire '
                     '88-dimensional invariant target over Q by the '
                     'character upper bound; a lower rank on this sample '
                     'would not prove a global deficiency. No full source '
                     'kernel, C_sigma, Fhat or gauge quotient is inferred.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'ranks': {p: row['joint'] for p, row in ranks.items()}}))


if __name__ == '__main__':
    main()
