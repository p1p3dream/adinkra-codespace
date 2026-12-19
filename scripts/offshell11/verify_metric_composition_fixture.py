#!/usr/bin/env python3
"""Independent exact product of two selected legacy metric map streams."""
import hashlib
import io
import json
import struct
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from verify_map_stream import verify

ROOT = Path(__file__).resolve().parents[2]
base = ROOT / 'docs/11d-offshell-work/P01'
bf_path = base / 'bf-alpha0-metric.off11'
fb_path = base / 'fb-p0-alpha0-metric-div6.off11'
out_path = base / 'bf-after-fb-metric-alpha0-p0.off11'
bf_bytes, fb_bytes, out_bytes = (path.read_bytes() for path in (bf_path, fb_path, out_path))
assert hashlib.sha256(bf_bytes).hexdigest() == '8ceba47303ebfbad89c4bb8ff657a45f9cf1febec63fdb3b617c1d4fac47f1d7'
assert hashlib.sha256(fb_bytes).hexdigest() == '704e23341482630d715cd39eb47d6c6b8e2f16c9b7cd7fa5e77ebc255b2e4a42'
bf_summary, fb_summary, out_summary = (verify(io.BytesIO(data)) for data in (bf_bytes, fb_bytes, out_bytes))
assert bf_summary['domain_hash'] == fb_summary['codomain_hash']
assert bf_summary['codomain_hash'] == fb_summary['domain_hash']
assert (bf_summary['terms'], fb_summary['terms']) == (121, 110)


def entries(data):
    source = io.BytesIO(data)
    source.seek(8 + 64 + 64 + 8 + 8 + 1 + 1 + 1 + 4)
    name_length = source.read(1)[0]
    source.seek(name_length, io.SEEK_CUR)
    count = struct.unpack('<Q', source.read(8))[0]
    result = []
    for _ in range(count):
        row, col = struct.unpack('<QQ', source.read(16))
        exponents = struct.unpack('<11H', source.read(22))
        length = struct.unpack('<H', source.read(2))[0]
        text = source.read(length).decode()
        assert text.startswith('Q:')
        result.append((row, col, exponents, Fraction(text[2:])))
    return result


bf = entries(bf_bytes)
fb = entries(fb_bytes)
assert all(not any(exponents) for _, _, exponents, _ in bf)
assert all(exponents == (1,) + (0,) * 10 for _, _, exponents, _ in fb)
fb_by_row = defaultdict(list)
for row, col, _, value in fb:
    fb_by_row[row].append((col, value))


def product(bf_entries):
    coefficients = defaultdict(Fraction)
    for row, middle, _, first in bf_entries:
        for col, second in fb_by_row[middle]:
            coefficients[row, col] += first * second
    return {key: value for key, value in coefficients.items() if value}


computed = product(bf)
assert len(computed) == 76
mutated = bf.copy()
index = next(i for i, (_, middle, _, _) in enumerate(mutated) if fb_by_row[middle])
row, middle, monomial, value = mutated[index]
mutated[index] = (row, middle, monomial, -value)
assert product(mutated) != computed

name = b'internal_bf_after_fb_metric_alpha0_p0_v1'
body = (b'OFF11MP1' + fb_summary['domain_hash'].encode() + bf_summary['codomain_hash'].encode()
        + struct.pack('<QQBBBiB', 66, 66, 0, 0, 0, 1, len(name)) + name
        + struct.pack('<Q', len(computed)))
for (row, col), value in sorted(computed.items()):
    text = f'Q:{value.numerator}/{value.denominator}'.encode()
    body += struct.pack('<QQ11HH', row, col, 1, *([0] * 10), len(text)) + text
expected = body + hashlib.sha256(body).digest()
assert out_bytes == expected
assert out_summary['terms'] == len(computed)
print(json.dumps({
    'schema': 'offshell11-metric-composition-fixture-v1',
    'operation': 'BF_metric(alpha=0) after six_FB_metric(p=0,alpha=0)/6',
    'input_sha256': [hashlib.sha256(x).hexdigest() for x in (bf_bytes, fb_bytes)],
    'source_terms': [len(bf), len(fb)],
    'product_terms': len(computed),
    'output_file_sha256': hashlib.sha256(out_bytes).hexdigest(),
    'output_bytes': len(out_bytes),
    'entire_output_stream_matches': True,
    'sign_mutation_detected': True,
    'scope': 'selected metric-block reference composition only; not a charge anticommutator or closure identity',
}, indent=2, sort_keys=True))
