#!/usr/bin/env python3
"""Exact Spin9 audit of the primitive degree-two L330 84-paired line."""

import hashlib
import itertools
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_morita_source_scalar_n0_v1 as source0
import direct_splitting_coupled_vector_320_transverse_form_frame_join_v1 as bridge
import p06_grade24_h3_type768_highest_gate as spinor


ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
PRIMITIVE = BASE / 'hook429_degree02_l330_primitive_export_v1.json'
FRAME = OLD / 'coupled_vector_320_transverse_form_frame_join_v1.json'
RADICAL = OLD / 'coupled_vector_320_radical_highest_k2_v1.json'
OUT = BASE / 'hook429_degree02_l330_84_scalar_audit_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def gaussian_integer(value):
    value = complex(value)
    assert value.real == int(value.real) and value.imag == int(value.imag)
    return int(value.real), int(value.imag)


def main():
    primitive = json.loads(PRIMITIVE.read_text())
    frame = json.loads(FRAME.read_text())
    radical = json.loads(RADICAL.read_text())
    assert all(data['passed'] for data in (primitive, frame, radical))
    assert [row['highest_weight'] for row in radical['irreps']] == [
        [2, 2, 0, 0], [2, 2, 2, 0]]
    natural = np.asarray([[complex(*value) for value in row]
                          for row in frame['vector_inverse_numerator']])
    w = bridge.wedge3(natural)
    g = w @ w.T
    assert w.shape == g.shape == (84, 84)
    assert np.array_equal(w, np.rint(w.real) + 1j * np.rint(w.imag))
    assert np.array_equal(g, np.rint(g.real) + 1j * np.rint(g.imag))
    assert all(np.count_nonzero(g[row]) == 1 for row in range(84))
    radical_pairs = list(itertools.combinations(range(16), 2))
    threeforms = list(itertools.combinations(range(9), 3))
    radical_index = {pair: i for i, pair in enumerate(radical_pairs)}
    physical = np.zeros((120, 84), dtype=np.complex128)
    for a, b, index, real, imag in primitive['records']:
        assert 44 <= index < 128
        physical[radical_index[(a, b)], index - 44] += complex(real, imag)
    assert np.count_nonzero(physical) == 672
    numerators = physical @ w.T
    assert np.array_equal(numerators, np.rint(numerators.real) +
                          1j * np.rint(numerators.imag))
    phase, _ = spinor.phase_adapter(spinor.read_gamma())
    abstract = {}
    for row, rad in enumerate(radical_pairs):
        for column in range(84):
            partner = int(np.flatnonzero(g[:, column])[0])
            denominator = gaussian_integer(g[partner, column])
            assert denominator[1] == 0 and denominator[0] in (-8, -16)
            value = gaussian_integer(numerators[row, column])
            if value == (0, 0):
                continue
            factor = complex(phase[rad[0]] * phase[rad[1]])
            assert factor in (1, -1, 1j, -1j)
            real, imag = gaussian_integer(complex(*value) / factor)
            coefficient = (Fraction(real, denominator[0]),
                           Fraction(imag, denominator[0]))
            assert coefficient[1] == 0
            abstract[(rad, threeforms[partner])] = coefficient[0]
    assert len(abstract) == 208
    assert all(value.denominator in (1, 2, 4) for value in abstract.values())
    assert all(tuple(source0.weight(axes)[j] +
                     sum(spinor.sw(a)[j] for a in rad)
                     for j in range(4)) == (0, 0, 0, 0)
               for rad, axes in abstract)
    for root in range(4):
        residual = defaultdict(Fraction)
        for (rad, axes), coefficient in abstract.items():
            for new, factor in source0.physical_roots('84', axes, root):
                residual[(rad, new)] += coefficient * factor
            for position, a in enumerate(rad):
                new = spinor.spin_raise(a, root)
                if new is not None:
                    pair = rad[:position] + (new,) + rad[position + 1:]
                    sign = source0.sign(pair)
                    if sign:
                        residual[(tuple(sorted(pair)), axes)] += coefficient * sign
        assert not any(residual.values())
    report = {
        'schema': 'hook429_degree02_l330_84_scalar_audit_v1', 'passed': True,
        'physical_support': 672, 'abstract_support': 208,
        'radical_degree': 2, 'physical_irrep': '84',
        'abstract_coefficient_denominators': [1, 2, 4],
        'weight_residuals': 0, 'raising_residuals': [0, 0, 0, 0],
        'abstract_records': [[list(rad), list(axes), value.numerator,
                              value.denominator]
                             for (rad, axes), value in sorted(abstract.items())],
        'proof': 'The physical 672-cell line is inverted through the exact monomial 84-form frame Gram matrix, without a floating-point inverse. Its 208 abstract coefficients have weight zero and vanish under all four Spin9 raising operators, so the raw L330 output is an invariant in radical exterior2 tensor physical84.',
        'boundary': 'Exact raw L330 invariant and frame audit, not a nonzero Fhat image, C_sigma source test, physical head or off-shell result.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (PRIMITIVE, FRAME, RADICAL, Path(source0.__file__),
                          Path(bridge.__file__), Path(spinor.__file__),
                          Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'physical_support': 672, 'abstract_support': 208}))


if __name__ == '__main__':
    main()
