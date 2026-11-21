#!/usr/bin/env python3
"""Verify a matrix-free Clebsch band contraction against an explicit scalar."""

import collections
import gzip
import hashlib
import json
from fractions import Fraction
from pathlib import Path

import direct_splitting_coupled_vector_320_fk_degree2_84_scalar_first_correction_basis_v1 as builder

ROOT = builder.ROOT
BASE = builder.BASE
SOURCE = BASE / 'coupled_vector_320_full_scalar_source_k3_v1.json'
RADICAL3 = builder.RADICAL
RADICAL4 = BASE / 'coupled_vector_320_radical_highest_k4_v1.json'
RADICAL2 = BASE / 'coupled_vector_320_radical_highest_k2_v1.json'
OUT = BASE / 'coupled_vector_320_factorized_band_canary_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def scalar_key(record):
    kind, axes, vector, spin, rad, value = record
    return (kind, tuple(axes), vector, spin, tuple(rad)), value


def radial_actions(radical, phase, functional, mode):
    result = collections.defaultdict(int)
    rf = 1
    for a in radical:
        rf *= phase[a]
    if mode == 'wedge':
        for beta in range(16):
            new = 15 - beta
            if new in radical:
                continue
            target = tuple(sorted((*radical, new)))
            value = functional.get(target, 0)
            if value:
                orientation = (-1) ** sum(new > old for old in radical)
                result[beta] += rf * (-phase[beta]) * orientation * value
    else:
        for pos, beta in enumerate(radical):
            target = tuple(a for i, a in enumerate(radical) if i != pos)
            value = functional.get(target, 0)
            if value:
                result[beta] += rf * (-1) ** pos * value
    return result


def main():
    manifest = json.loads(SOURCE.read_text())
    assert manifest['passed']
    source = json.loads(gzip.decompress(
        (ROOT / manifest['payload_path']).read_bytes()))['blocks'][0]
    summary = manifest['blocks'][0]
    phase, _ = builder.spin.phase_adapter(builder.spin.read_gamma())
    highest3 = json.loads(RADICAL3.read_text())['irreps'][0]
    highest_source = json.loads(builder.SOURCE.read_text())['source'][0]['basis'][0]
    seed = {(kind, tuple(axes), vector, spin): value
            for kind, axes, vector, spin, value in highest_source}
    module, gram_inv, _, _, _ = builder.radical_module(0, highest3, phase)
    factor = []
    for _, path in module:
        lowered = seed
        for root in path:
            lowered = builder.lower_src(lowered, root)
        factor.append(lowered)
    scale = Fraction(summary['invariant_pairing_denominator'],
                     summary['primitive_gcd'])
    explicit = dict(scalar_key(record) for record in source['primitive_coefficients'])
    assert len(explicit) == summary['scalar_support']
    checks = []
    for mode, path, sign in (
            ('wedge', RADICAL4, 1),
            ('contraction', RADICAL2, -1)):
        high = json.loads(path.read_text())['irreps']
        for target_index, block in enumerate(high):
            functional = {tuple(sorted(15 - a for a in axes)): sign * value
                          for axes, value in block['basis_support']}
            direct = collections.defaultdict(int)
            for (kind, axes, vector, spin, radical), value in explicit.items():
                for beta, coefficient in radial_actions(
                        radical, phase, functional, mode).items():
                    direct[(kind, axes, vector, spin, beta)] += value * coefficient
            direct = {key: value for key, value in direct.items() if value}

            radial = []
            for radical_vector, _ in module:
                combined = collections.defaultdict(int)
                for radical_indices, value in radical_vector.items():
                    for beta, coefficient in radial_actions(
                            radical_indices, phase, functional, mode).items():
                        combined[beta] += value * coefficient
                radial.append({key: value for key, value in combined.items() if value})
            calculated = collections.defaultdict(Fraction)
            for i, source_vector in enumerate(factor):
                coeffs = collections.defaultdict(Fraction)
                for j, inverse in gram_inv[i].items():
                    for beta, value in radial[j].items():
                        coeffs[beta] += inverse * value
                for beta, coefficient in coeffs.items():
                    if coefficient:
                        for key, value in source_vector.items():
                            calculated[(*key, beta)] += scale * coefficient * value
            calculated = {key: value for key, value in calculated.items() if value}
            assert calculated == direct
            checks.append({'mode': mode, 'target_irrep_index': target_index,
                           'nonzero_abstract_factor_charge_cells': len(direct),
                           'exact_cell_mismatches': 0})
    report = {
        'schema': 'coupled-vector-320-factorized-band-canary-v1',
        'passed': True, 'source_radical_degree': 3,
        'source_irrep_index': 0, 'source_factor_line_index': 0,
        'checks': checks,
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (SOURCE, ROOT / manifest['payload_path'], RADICAL3,
                          RADICAL4, RADICAL2, builder.SOURCE,
                          Path(builder.__file__), Path(__file__))},
        'boundary': 'Exact matrix-free Gram-inverse band contraction equals explicit primitive-scalar contraction across every target type at one degree-three source line. This validates a factorized route, not all bands or an integral DVR matrix.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'checks': len(checks),
                      'nonzero_cells': sum(x['nonzero_abstract_factor_charge_cells']
                                           for x in checks)}))


if __name__ == '__main__':
    main()
