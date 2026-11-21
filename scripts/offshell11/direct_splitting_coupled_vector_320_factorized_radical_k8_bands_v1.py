#!/usr/bin/env python3
"""Sparse exact radical Clebsch couplings for k8 wedge and contraction bands."""

import collections
import gzip
import hashlib
import json
from fractions import Fraction
from pathlib import Path

import direct_splitting_coupled_vector_320_factorized_band_canary_v1 as canary
import p06_grade24_h3_type768_highest_gate as spinor

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
MODULE = BASE / 'coupled_vector_320_radical_module_k8_v1.json'
HIGH7 = BASE / 'coupled_vector_320_radical_highest_k7_v1.json'
HIGH8 = BASE / 'coupled_vector_320_radical_highest_k8_v1.json'
HIGH9 = BASE / 'coupled_vector_320_radical_highest_k9_v1.json'
OUT = BASE / 'coupled_vector_320_factorized_radical_k8_bands_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    module = json.loads(MODULE.read_text())
    assert module['passed']
    source_high = json.loads(HIGH8.read_text())['irreps']
    assert len(source_high) == len(module['shards']) == 14
    phase, _ = spinor.phase_adapter(spinor.read_gamma())
    targets = [
        ('wedge', 9, 1, json.loads(HIGH9.read_text())['irreps']),
        ('contraction', 7, -1, json.loads(HIGH7.read_text())['irreps']),
    ]
    shards = []
    for source_irrep, source_shard in enumerate(module['shards']):
        data = json.loads(gzip.decompress(
            (ROOT / source_shard['payload_path']).read_bytes()))
        vectors = [{tuple(axes): value for axes, value in record['support']}
                   for record in data['accepted_lowering_vectors']]
        inverse = [[(j, Fraction(num, den)) for j, num, den in row]
                   for row in data['gram_inverse_rows']]
        assert len(vectors) == len(inverse) == source_shard['dimension']
        high_functional = {tuple(sorted(15-a for a in axes)): value
                           for axes, value in source_high[source_irrep]['basis_support']}
        ell = [sum(value * high_functional.get(axes, 0)
                   for axes, value in vector.items()) for vector in vectors]
        coordinates = [sum(value * ell[j] for j, value in row)
                       for row in inverse]
        assert coordinates[0] in (-1, 1)
        assert all(value == 0 for value in coordinates[1:])
        q = int(coordinates[0])
        channels = []
        for mode, target_degree, sign, high in targets:
            for target_irrep, target in enumerate(high):
                functional = {tuple(sorted(15-a for a in axes)): sign * value
                              for axes, value in target['basis_support']}
                radial = []
                for vector in vectors:
                    values = collections.defaultdict(int)
                    for indices, coefficient in vector.items():
                        for beta, action in canary.radial_actions(
                                indices, phase, functional, mode).items():
                            values[beta] += coefficient * action
                    radial.append({beta: value for beta, value in values.items()
                                   if value})
                entries = []
                denominators = set()
                for i, row in enumerate(inverse):
                    coefficients = collections.defaultdict(Fraction)
                    for j, value in row:
                        for beta, action in radial[j].items():
                            coefficients[beta] += value * action / q
                    for beta, value in sorted(coefficients.items()):
                        if value:
                            entries.append([i, beta, value.numerator,
                                            value.denominator])
                            denominators.add(value.denominator)
                channels.append({'mode': mode,
                                 'target_degree': target_degree,
                                 'target_irrep_index': target_irrep,
                                 'target_weight_doubled': target['highest_weight'],
                                 'nonzero_couplings': len(entries),
                                 'distinct_denominators': sorted(denominators),
                                 'couplings': entries})
        path = BASE / (f'coupled_vector_320_factorized_radical_k8_'
                       f'irrep{source_irrep}_v1.json.gz')
        raw = json.dumps({'schema': 'coupled-vector-320-factorized-radical-k8-shard-v1',
                          'source_irrep_index': source_irrep,
                          'source_weight_doubled': source_shard['highest_weight'],
                          'channels': channels},
                         separators=(',', ':'), sort_keys=True).encode()
        path.write_bytes(gzip.compress(raw, mtime=0))
        shards.append({'source_irrep_index': source_irrep,
                       'source_weight_doubled': source_shard['highest_weight'],
                       'source_radical_dimension': len(vectors),
                       'raw_coevaluation_highest_sign': q,
                       'channels': len(channels),
                       'nonzero_couplings': sum(x['nonzero_couplings']
                                                for x in channels),
                       'payload_path': str(path.relative_to(ROOT)),
                       'payload_sha256': sha(path),
                       'uncompressed_payload_sha256': hashlib.sha256(raw).hexdigest(),
                       'uncompressed_payload_bytes': len(raw)})
        print(f'irrep {source_irrep} couplings {shards[-1]["nonzero_couplings"]} sealed',
              flush=True)
    assert len(shards) == 14
    report = {
        'schema': 'coupled-vector-320-factorized-radical-k8-bands-v1',
        'passed': True,
        'source_degree': 8,
        'target_degrees': [7, 9],
        'source_irrep_shards': shards,
        'nonzero_radical_couplings': sum(x['nonzero_couplings'] for x in shards),
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (MODULE, HIGH7, HIGH8, HIGH9,
                          *(ROOT / x['payload_path'] for x in module['shards']),
                          Path(canary.__file__), Path(spinor.__file__),
                          Path(__file__))},
        'boundary': 'Exact matrix-free radial couplings for every source and adjacent target irrep at degree eight, normalized to unit highest contraction. External-physical factor joins and full scalar wedge/contraction matrices remain to be computed.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT),
                      'nonzero_couplings': report['nonzero_radical_couplings']}))


if __name__ == '__main__':
    main()
