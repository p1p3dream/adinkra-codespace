#!/usr/bin/env python3
"""Small exact diagnostic for the frozen-to-abstract Lorentz index adapter."""
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import hashlib
import json
import random

import numpy as np

from certify_charge_channel_basis import permutation, product
from construct_p04_degree1_clifford_basis import evaluation, ORDERS

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'docs/11d-offshell-work/P04/charge-channels-20261030'
LAYOUT = json.loads((ROOT / 'docs/11d-offshell-work/P00/legacy-layouts.json').read_text())['formats']
MANIFEST = json.loads((BASE / 'clifford-intertwiner-basis.json').read_text())
ETA = [-1] + [1] * 10


def solve(matrix, right):
    n = len(matrix)
    a = [[Fraction(x) for x in row] + [Fraction(y)] for row, y in zip(matrix, right)]
    for col in range(n):
        found = next((r for r in range(col, n) if a[r][col]), None)
        assert found is not None
        a[col], a[found] = a[found], a[col]
        scale = a[col][col]
        a[col] = [v / scale for v in a[col]]
        for r in range(n):
            if r != col and a[r][col]:
                factor = a[r][col]
                a[r] = [x - factor * y for x, y in zip(a[r], a[col])]
    return [row[-1] for row in a]


def sign(mask, axes, momentum, output_vector, input_vector):
    result = 1
    if mask & 1:
        result *= ETA[momentum]
    if mask & 2:
        result *= ETA[output_vector]
    if mask & 4:
        result *= ETA[input_vector]
    if mask & 8:
        for axis in axes:
            result *= ETA[axis]
    return result


def main():
    for key in ('H1760MJ1', 'EQSUSYP1', 'FERMEUH1'):
        meta = LAYOUT[key]
        assert hashlib.sha256((ROOT / meta['path']).read_bytes()).hexdigest() == meta['sha256']
    raw = (ROOT / LAYOUT['H1760MJ1']['path']).read_bytes()
    offset = 8 + 2 * 1024 * 8
    gamma = [permutation(raw[offset + 1024 * i:offset + 1024 * (i + 1)]) for i in range(11)]
    edges = np.fromfile(BASE / 'channel-edges.bin', dtype='<i4').reshape(528, 32, 2)
    jmeta = LAYOUT['FERMEUH1']
    j9 = np.memmap(ROOT / jmeta['path'], mode='r', dtype='<i2',
                   offset=jmeta['arrays'][1]['offset'], shape=(528, 352, 352))
    kmeta = LAYOUT['EQSUSYP1']
    kf = np.memmap(ROOT / kmeta['path'], mode='r', dtype='<i2',
                   offset=kmeta['arrays'][1]['offset'], shape=(11, 352, 352))
    forms = {grade: list(combinations(range(11), grade)) for grade in (1, 2, 5)}
    channel_start = {1: 0, 2: 11, 5: 66}
    form_cache = {}
    value_cache = {}

    def row(grade, axes, momentum, output_vector, input_vector, spinor_input, spinor_output, selected):
        if axes not in form_cache:
            action = [(i, 1) for i in range(32)]
            for axis in axes:
                action = product(action, gamma[axis])
            form_cache[axes] = action
        factors = [form_cache[axes], gamma[momentum], gamma[output_vector], gamma[input_vector]]
        full = evaluation(factors, spinor_input, spinor_output)
        return [full[i] for i in selected]

    def raw_value(grade, axes, momentum, output_vector, input_vector, spinor_input, spinor_output):
        key = (grade, axes, momentum, output_vector, input_vector, spinor_input, spinor_output)
        if key not in value_cache:
            channel = channel_start[grade] + forms[grade].index(axes)
            out = output_vector * 32 + spinor_output
            inp = input_vector * 32 + spinor_input
            kcol = kf[momentum, :, inp].astype(np.int64)
            total = 0
            for pair, coefficient in edges[channel]:
                total += int(coefficient) * int(j9[int(pair), out, :].astype(np.int64) @ kcol)
            value_cache[key] = total
        return value_cache[key]

    results = []
    for group in MANIFEST['results']:
        grade = group['charge_form_degree']
        selected = group['selected_product_order_indices']
        witnesses = group['minor_rows']
        matrix = [row(grade, tuple(w['form_axes']), w['momentum_axis'], w['output_vector_axis'],
                      w['input_vector_axis'], w['spinor_input'], w['spinor_output'], selected)
                  for w in witnesses]
        assert matrix == [[w['evaluation'][i] for i in selected] for w in witnesses]
        rng = random.Random(91400 + grade)
        validation = []
        for trial in range(250):
            axes = forms[grade][rng.randrange(len(forms[grade]))]
            momentum = rng.randrange(11)
            output_vector = rng.randrange(11)
            input_vector = rng.randrange(11)
            spinor_input = rng.randrange(32)
            for spinor_output in range(32):
                r = row(grade, axes, momentum, output_vector, input_vector,
                        spinor_input, spinor_output, selected)
                if trial < 50 or any(r):
                    validation.append((axes, momentum, output_vector, input_vector,
                                       spinor_input, spinor_output, r))
        candidates = []
        for mask in range(16):
            right = [sign(mask, tuple(w['form_axes']), w['momentum_axis'], w['output_vector_axis'],
                          w['input_vector_axis']) *
                     raw_value(grade, tuple(w['form_axes']), w['momentum_axis'],
                               w['output_vector_axis'], w['input_vector_axis'],
                               w['spinor_input'], w['spinor_output']) for w in witnesses]
            coefficients = solve(matrix, right)
            bad = 0
            first = None
            for axes, momentum, output_vector, input_vector, spinor_input, spinor_output, r in validation:
                got = sum(x * y for x, y in zip(r, coefficients))
                want = sign(mask, axes, momentum, output_vector, input_vector) * raw_value(
                    grade, axes, momentum, output_vector, input_vector, spinor_input, spinor_output)
                if got != want:
                    bad += 1
                    if first is None:
                        first = {'axes': axes, 'momentum': momentum, 'output_vector': output_vector,
                                 'input_vector': input_vector, 'spinor_input': spinor_input,
                                 'spinor_output': spinor_output, 'got': str(got), 'want': want}
            candidates.append({'mask': mask, 'bad': bad,
                               'coefficients': [str(x) for x in coefficients],
                               'first_mismatch': first})
        results.append({'grade': grade, 'validation_rows': len(validation),
                        'candidates': candidates})
    receipt = {'schema': 'offshell11-p04-internal-vector-variance-fit-v1',
               'source_sha256': {key: LAYOUT[key]['sha256'] for key in ('H1760MJ1', 'EQSUSYP1', 'FERMEUH1')},
               'mask_bits': {'1': 'momentum eta sign', '2': 'output vector eta sign',
                             '4': 'input vector eta sign', '8': 'charge-form eta product sign'},
               'results': results,
               'scope': 'small sampled adapter diagnostic only; no full-coordinate certificate or physical real-source identification'}
    (BASE / 'variance-fit.json').write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(json.dumps([{'grade': g['grade'], 'rows': g['validation_rows'],
                       'passing_masks': [c['mask'] for c in g['candidates'] if c['bad'] == 0],
                       'minimum_bad': min(c['bad'] for c in g['candidates'])} for g in results], sort_keys=True))


if __name__ == '__main__':
    main()
