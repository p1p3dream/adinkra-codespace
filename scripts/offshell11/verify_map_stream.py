#!/usr/bin/env python3
"""Independent sequential verifier for OFF11MP1 map streams."""
import argparse
import hashlib
import io
import json
import math
import re
import struct
from pathlib import Path

RATIONAL = re.compile(r'-?(?:0|[1-9][0-9]*)/[1-9][0-9]*\Z')


def rational(text):
    if not RATIONAL.fullmatch(text):
        raise ValueError('noncanonical rational')
    numerator, denominator = map(int, text.split('/'))
    if text != f'{numerator}/{denominator}':
        raise ValueError('noncanonical integer spelling')
    if math.gcd(numerator, denominator) != 1 or (numerator == 0 and denominator != 1):
        raise ValueError('unreduced rational')
    return numerator


def coefficient(text, field):
    if field == 0 and text.startswith('Q:'):
        return rational(text[2:]) != 0
    if field == 1 and text.startswith('Qi:'):
        parts = text[3:].split(',')
        if len(parts) == 2:
            return rational(parts[0]) != 0 or rational(parts[1]) != 0
    raise ValueError('field or coefficient encoding')


class HashedReader:
    def __init__(self, stream):
        self.stream = stream
        self.hash = hashlib.sha256()

    def take(self, size):
        data = self.stream.read(size)
        if len(data) != size:
            raise ValueError('truncated map')
        self.hash.update(data)
        return data

    def unpack(self, fmt):
        return struct.unpack('<' + fmt, self.take(struct.calcsize('<' + fmt)))[0]


def verify(stream):
    source = HashedReader(stream)
    if source.take(8) != b'OFF11MP1':
        raise ValueError('map magic')
    hashes = [source.take(64).decode('ascii') for _ in range(2)]
    if any(len(h) != 64 or not re.fullmatch('[0-9a-f]{64}', h) for h in hashes):
        raise ValueError('basis hashes')
    domain, codomain = source.unpack('Q'), source.unpack('Q')
    field, ideal, parity = (source.unpack('B') for _ in range(3))
    if field not in (0, 1) or ideal not in (0, 1) or parity not in (0, 1):
        raise ValueError('map tags')
    degree_shift = source.unpack('i')
    name_length = source.unpack('B')
    if not 1 <= name_length <= 128:
        raise ValueError('normalization length')
    normalization = source.take(name_length).decode('ascii')
    if not re.fullmatch('[a-z0-9_]+', normalization):
        raise ValueError('normalization name')
    terms = source.unpack('Q')
    previous = None
    for _ in range(terms):
        row, column = source.unpack('Q'), source.unpack('Q')
        if row >= codomain or column >= domain:
            raise ValueError('term bounds')
        exponents = tuple(source.unpack('H') for _ in range(11))
        key = (row, column, sum(exponents), tuple(-x for x in reversed(exponents)))
        if previous is not None and key <= previous:
            raise ValueError('term order or duplicate')
        previous = key
        length = source.unpack('H')
        if not 1 <= length <= 4096:
            raise ValueError('coefficient length')
        encoded = source.take(length).decode('ascii')
        if not coefficient(encoded, field):
            raise ValueError('zero coefficient')
    digest = source.hash.digest()
    if stream.read(32) != digest or stream.read(1):
        raise ValueError('footer or trailing data')
    return {'schema': 'offshell11-stream-verification-v1',
            'domain_hash': hashes[0], 'codomain_hash': hashes[1],
            'domain_dimension': domain, 'codomain_dimension': codomain,
            'field': 'Q' if field == 0 else 'Q(i)',
            'ideal': 'none' if ideal == 0 else 'null_cone_unreduced',
            'parity': parity, 'degree_shift': degree_shift,
            'normalization_id': normalization, 'terms': terms,
            'body_sha256': digest.hex(), 'verified': True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('path', type=Path)
    args = parser.parse_args()
    with args.path.open('rb') as stream:
        report = verify(stream)
    file_hash = hashlib.sha256()
    with args.path.open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            file_hash.update(block)
    report['file_sha256'] = file_hash.hexdigest()
    report['file_bytes'] = args.path.stat().st_size
    report['path'] = str(args.path)
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
