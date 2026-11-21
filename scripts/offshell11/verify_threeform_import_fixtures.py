#!/usr/bin/env python3
"""Independent complete-byte controls for two bounded three-form imports."""
import hashlib
import itertools
import json
import struct
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
layout = json.loads((ROOT / 'docs/11d-offshell-work/P00/legacy-layouts.json').read_text())['formats']
payload = ROOT / layout['QGAUGEP1']['path']
basis = ROOT / layout['H1760MJ1']['path']
for key, path in [('QGAUGEP1', payload), ('H1760MJ1', basis)]:
    assert path.stat().st_size == layout[key]['expected_bytes']
    assert hashlib.sha256(path.read_bytes()).hexdigest() == layout[key]['sha256']
with basis.open('rb') as stream:
    stream.seek(8 + 2 * 1024 * 8)
    gamma = stream.read(11 * 1024)
    charge = stream.read(1024)
assert len(gamma) == 11 * 1024 and len(charge) == 1024


def step(axis, spin):
    column = [int.from_bytes(gamma[axis * 1024 + row * 32 + spin:
                                   axis * 1024 + row * 32 + spin + 1], 'little', signed=True)
              for row in range(32)]
    hits = [(row, value) for row, value in enumerate(column) if value]
    assert len(hits) == 1 and abs(hits[0][1]) == 1
    return hits[0]


actions = [[step(axis, spin) for spin in range(32)] for axis in range(11)]
charge_matrix = [[int.from_bytes(charge[row * 32 + col:row * 32 + col + 1], 'little', signed=True)
                  for col in range(32)] for row in range(32)]


def word(axes, spin):
    value = 1
    for axis in reversed(axes):
        spin, sign = actions[axis][spin]
        value *= sign
    return spin, value


def lowered(axes, alpha, spin):
    out, sign = word(axes, spin)
    if 0 in axes:
        sign = -sign
    return sign * charge_matrix[alpha][out]


def basis_hash(prefix, labels):
    return hashlib.sha256((prefix + '\n' + ''.join(label + '\n' for label in labels)).encode()).hexdigest()


tri = list(itertools.combinations(range(11), 3))
assert len(tri) == 165
threeform_hash = basis_hash('offshell11:threeform:v1', [f'A_{a}_{b}_{c}' for a, b, c in tri])
fermion_hash = basis_hash('offshell11:fermion:v1',
                         [f'psi_{a}_{spin}' for a in range(11) for spin in range(32)])


def encode_term(row, col, exp, coefficient):
    assert coefficient
    value = Fraction(coefficient)
    text = f'Q:{value.numerator}/{value.denominator}'.encode()
    return struct.pack('<QQ11HH', row, col, *exp, len(text)) + text


def encode_stream(domain_hash, codomain_hash, domain_dim, codomain_dim, degree, name, terms):
    name = name.encode()
    body = (b'OFF11MP1' + domain_hash.encode() + codomain_hash.encode()
            + struct.pack('<QQBBBiB', domain_dim, codomain_dim, 0, 0, 1, degree, len(name))
            + name + struct.pack('<Q', len(terms)) + b''.join(terms))
    return body + hashlib.sha256(body).digest()


bf_expected = [[0] * 352 for _ in range(165)]
for tri_idx, (a, b, c) in enumerate(tri):
    for spin in range(32):
        for vector, axes, sign in ((c, (a, b), -1), (b, (a, c), 1), (a, (b, c), -1)):
            bf_expected[tri_idx][vector * 32 + spin] += sign * lowered(axes, 0, spin)
bf_terms = []
bf_checked = 0
with payload.open('rb') as stream:
    stream.seek(32 + 66 * 352 * 4)
    for row in range(165):
        for col in range(352):
            got = struct.unpack('<i', stream.read(4))[0]
            want = bf_expected[row][col]
            assert got == want, ('BF', row, col, got, want)
            bf_checked += 1
            if want:
                bf_terms.append(encode_term(row, col, [0] * 11, want))

fb_expected = [[0] * 165 for _ in range(352)]
for tri_idx, (a, b, c) in enumerate(tri):
    if 0 in (a, b, c):
        continue
    quad = (0, a, b, c)
    for vector in range(11):
        if vector in quad:
            position = quad.index(vector)
            axes = quad[:position] + quad[position + 1:]
            factor = -2 * ((-1) ** position)
        else:
            axes = (vector,) + quad
            factor = 1
        out, sign = word(axes, 0)
        fb_expected[vector * 32 + out][tri_idx] = factor * sign
fb_terms = []
fb_checked = 0
with payload.open('rb') as stream:
    stream.seek(10_407_968)
    for row in range(352):
        for source_col in range(231):
            got = struct.unpack('<i', stream.read(4))[0]
            if source_col < 66:
                continue
            col = source_col - 66
            want = fb_expected[row][col]
            assert got == want, ('FB', row, col, got, want)
            fb_checked += 1
            if want:
                fb_terms.append(encode_term(row, col, [1] + [0] * 10, Fraction(want, 6)))

bf_bytes = encode_stream(fermion_hash, threeform_hash, 352, 165, 0,
                         'internal_bf_alpha0_threeform_slice_v1', bf_terms)
fb_bytes = encode_stream(threeform_hash, fermion_hash, 165, 352, 1,
                         'internal_fb_p0_alpha0_threeform_div6_v1', fb_terms)
bf_file = ROOT / 'docs/11d-offshell-work/P01/bf-alpha0-threeform.off11'
fb_file = ROOT / 'docs/11d-offshell-work/P01/fb-p0-alpha0-threeform-div6.off11'
assert bf_file.read_bytes() == bf_bytes
assert fb_file.read_bytes() == fb_bytes
assert hashlib.sha256(payload.read_bytes()).hexdigest() == layout['QGAUGEP1']['sha256']
assert hashlib.sha256(basis.read_bytes()).hexdigest() == layout['H1760MJ1']['sha256']
assert bf_checked == fb_checked == 58_080
assert len(bf_terms) == 495 and len(fb_terms) == 1320
assert len(bf_terms) + 121 == 616 and len(fb_terms) + 110 == 1430
assert bf_expected[tri.index((0, 1, 2))] != [0] * 352
assert any(abs(value) == 2 for row in fb_expected for value in row)
print(json.dumps({
    'schema': 'offshell11-threeform-import-fixtures-v1',
    'QGAUGEP1_sha256': layout['QGAUGEP1']['sha256'],
    'H1760MJ1_sha256': layout['H1760MJ1']['sha256'],
    'threeform_basis_sha256': threeform_hash,
    'fermion_basis_sha256': fermion_hash,
    'BF': {'source_cells_checked': bf_checked, 'nonzero_terms': len(bf_terms),
           'fixture_bytes': len(bf_bytes), 'fixture_sha256': hashlib.sha256(bf_bytes).hexdigest()},
    'six_FB_div6': {'source_cells_checked': fb_checked, 'nonzero_terms': len(fb_terms),
                    'fixture_bytes': len(fb_bytes), 'fixture_sha256': hashlib.sha256(fb_bytes).hexdigest()},
    'both_entire_streams_match': True,
    'combined_with_existing_metric_slice_nonzeros': {'BF_alpha0': 616, 'six_FB_p0_alpha0': 1430},
    'scope': 'one BF three-form charge and one six_FB three-form momentum/charge slice; formal internal convention, not full import or closure',
}, indent=2, sort_keys=True))
