#!/usr/bin/env python3
"""Transport one conditional Grassmann star through both Fourier adapters."""
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
work = ROOT / 'docs/11d-offshell-work/P00'
branches = json.loads((work / 'fourier-sign-branches-v1.json').read_text())
bilinears = json.loads((work / 'grassmann-reality-parity-v2.json').read_text())
assert branches['schema'] == 'offshell11-fourier-sign-branches-v1'
assert bilinears['schema'] == 'offshell11-grassmann-reality-parity-v2'
assert bilinears['odd_bilinear_star_sign_by_degree']['1'] == -1
assert bilinears['odd_bilinear_star_sign_by_degree']['2'] == 1


def phase_sign(values):
    coefficient = [Fraction(x) for x in values]
    assert len(coefficient) == 4 and any(coefficient)
    real = coefficient[0] != 0 or coefficient[2] != 0
    imaginary = coefficient[1] != 0 or coefficient[3] != 0
    assert real != imaginary, 'mixed phase does not have a star sign'
    return 1 if real else -1


source = {'h': 1, 'A3': -1, 'psi': 1, 'epsilon': 1,
          'xi': 1, 'Lambda2': -1, 'epsilon_gauge': 1}
results = []
for item in branches['branches']:
    a, b, c, d, s = 1, phase_sign(item['b']), phase_sign(item['c']), phase_sign(item['d']), phase_sign(item['s'])
    assert b == s == -1
    internal = {'h': a * source['h'], 'A3': b * source['A3'],
                'psi': c * source['psi'], 'epsilon': d * source['epsilon'],
                'p_operator': s}
    # Source gauge-parameter scales are a*s, b*s, c*s respectively.
    internal.update({'xi': a * s * source['xi'],
                     'Lambda2': b * s * source['Lambda2'],
                     'epsilon_gauge': c * s * source['epsilon_gauge']})
    # Frozen BF matrices are real symmetric in the relevant rank-1/2 blocks.
    bf_star = -internal['epsilon'] * internal['psi']
    assert bf_star == internal['h'] == internal['A3'] == 1
    fb_star = internal['epsilon'] * internal['p_operator']
    assert fb_star == internal['psi']
    for field, parameter in [('h', 'xi'), ('A3', 'Lambda2'), ('psi', 'epsilon_gauge')]:
        assert internal['p_operator'] * internal[parameter] == internal[field]
    # The symmetric real translation bilinear of two odd parameters is
    # anti-real; p=-/+i partial is anti-real, so their product is real.
    translation_star = (-internal['epsilon'] * internal['epsilon']) * internal['p_operator']
    assert translation_star == 1
    if item['fourier_sign'] == 1:
        assert internal == {'h': 1, 'A3': 1, 'psi': 1, 'epsilon': -1,
                            'p_operator': -1, 'xi': -1,
                            'Lambda2': -1, 'epsilon_gauge': -1}
    else:
        assert internal == {'h': 1, 'A3': 1, 'psi': -1, 'epsilon': 1,
                            'p_operator': -1, 'xi': -1,
                            'Lambda2': -1, 'epsilon_gauge': 1}
    results.append({'fourier_sign': item['fourier_sign'],
                    'interaction_sign': item['interaction_sign'],
                    'internal_star_signs': internal,
                    'bosonic_BF_variations_real': True,
                    'fermionic_FB_variation_has_psi_parity': True,
                    'three_gauge_variations_match_field_parity': True,
                    'translation_even_real': True})

print(json.dumps({
    'schema': 'offshell11-real-structure-transport-v2',
    'source_star_signs': source,
    'branches': results,
    'all_four_branches_consistent': True,
    'scope': 'conditional ordinary-Grassmann real-space star transported through formal scalar adapters; p star=-p as -/+i partial operator, not fixed-momentum conjugation; no source-imposed reality or full action/closure bridge',
}, indent=2, sort_keys=True))
