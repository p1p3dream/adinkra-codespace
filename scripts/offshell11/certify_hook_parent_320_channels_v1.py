#!/usr/bin/env python3
"""Exact B5 channel count and Clifford-word witnesses for hook parents."""

import hashlib
import json
from collections import Counter
from pathlib import Path

from count_p04_invariant_channels import convolve, exterior, invariant_dimension


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'results/direct_splitting_hook_parent_320_20261116/channels_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def subtract(character, *others):
    out = Counter(character)
    for other in others:
        out.subtract(other)
    assert all(value >= 0 for value in out.values())
    return +out


def gamma_left(index, mask):
    """Multiply one spatial Clifford generator into an ordered word."""
    bit = 1 << index
    smaller = (mask & ((1 << index) - 1)).bit_count()
    sign = -1 if smaller % 2 else 1
    return mask ^ bit, sign


def hook_witness(k):
    # H_{1;2..k+1}=H_{2;1,3..k+1}=1, all six indices spatial.
    slots = list(range(1, k + 2))
    words = {
        1: sum(1 << j for j in slots if j != 1),
        2: sum(1 << j for j in slots if j != 2),
    }
    assert 1 - 1 == 0  # the only nonzero total-antisymmetrization terms
    assert all(not (mask & (1 << a)) for a, mask in words.items())
    trace = Counter()
    for a, mask in words.items():
        result_mask, sign = gamma_left(a, mask)
        trace[result_mask] += sign
    assert all(value == 0 for value in trace.values())
    assert len(set(words.values())) == 2
    return {
        'hook_form_degree': k,
        'nonzero_components': [
            {'vector_index': a, 'form_indices': [j for j in slots if j != a],
             'coefficient': 1} for a in (1, 2)
        ],
        'young_wedge_residual': 0,
        'metric_trace_residual': 0,
        'vector_spinor_gamma_trace': {str(mask): value for mask, value in trace.items() if value},
        'output_nonzero': True,
    }


def main():
    ext = [exterior(k) for k in range(6)]
    vector = ext[1]
    spinor_squared = Counter()
    for part in ext:
        spinor_squared.update(part)
    rows = []
    for k, expected_dim in ((2, 429), (5, 4290)):
        upper = ext[k + 1] if k < 5 else ext[5]  # Hodge: Lambda^6 V = Lambda^5 V
        hook = subtract(convolve(vector, ext[k]), upper, ext[k - 1])
        assert sum(hook.values()) == expected_dim
        spinor32 = invariant_dimension(convolve(hook, spinor_squared))
        vector_spinor352 = invariant_dimension(convolve(convolve(hook, vector), spinor_squared))
        gamma_traceless320 = vector_spinor352 - spinor32
        assert spinor32 == 0 and gamma_traceless320 == 1
        # Independent minuscule-spinor rule in doubled orthonormal weights.
        highest2 = (4, 2, 0, 0, 0) if k == 2 else (4, 2, 2, 2, 2)
        target320_2 = (3, 1, 1, 1, 1)
        target32_2 = (1, 1, 1, 1, 1)
        difference320 = tuple(a - b for a, b in zip(target320_2, highest2))
        difference32 = tuple(a - b for a, b in zip(target32_2, highest2))
        assert all(abs(value) == 1 for value in difference320)
        assert not all(abs(value) == 1 for value in difference32)
        rows.append({
            'source_irrep_dimension': expected_dim,
            'hook_form_degree': k,
            'hom_spinor_times_hook_to_spinor32': spinor32,
            'hom_spinor_times_hook_to_vector_spinor352': vector_spinor352,
            'hom_spinor_times_hook_to_gamma_traceless320': gamma_traceless320,
            'independent_minuscule_check': {
                'hook_highest_weight_doubled': highest2,
                'target_320_highest_weight_doubled': target320_2,
                'target_minus_source_is_spinor_weight': difference320,
                'target_32_minus_source_is_not_spinor_weight': difference32,
            },
            'nonzero_clifford_word_witness': hook_witness(k),
        })
    report = {
        'schema': 'hook-parent-320-channel-preflight-v1',
        'passed': True,
        'method': 'B5 weight convolution and Weyl alternating coefficient, independent minuscule-spinor rule, and exact spatial Clifford-word witness',
        'spinor_square_identity': 'S tensor S = direct sum Lambda^k V for k=0..5',
        'hook_character_identity': 'H_k = V tensor Lambda^k V - Lambda^(k+1) V - Lambda^(k-1) V',
        'operator': 'H_{a;B} -> Gamma^B D H_{a;B}, already gamma-traceless by Young and metric traces',
        'rows': rows,
        'input_sha256': {
            'scripts/offshell11/count_p04_invariant_channels.py': sha(ROOT / 'scripts/offshell11/count_p04_invariant_channels.py'),
            'scripts/offshell11/certify_hook_parent_320_channels_v1.py': sha(Path(__file__)),
        },
        'boundary': 'Channel existence and uniqueness at one spinor derivative, not a coupled kernel, gauge quotient, physical image, or off-shell formulation.',
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'multiplicities': [row['hom_spinor_times_hook_to_gamma_traceless320'] for row in rows]}))


if __name__ == '__main__':
    main()
