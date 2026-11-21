#!/usr/bin/env python3
"""Independent full-byte control for the bounded legacy BF map import."""
import hashlib
import json
import struct
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PAYLOAD = ROOT / 'results/component_susy_gauge_polynomial_v1/device.json.bin'
BASIS = ROOT / 'results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin'
FIXTURE = ROOT / 'docs/11d-offshell-work/P01/bf-alpha0-metric.off11'
LAYOUT = json.loads((ROOT / 'docs/11d-offshell-work/P00/legacy-layouts.json').read_text())['formats']


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def basis_hash(prefix, labels):
    return hashlib.sha256((prefix + '\n' + ''.join(label + '\n' for label in labels)).encode()).hexdigest()


def expected_bytes():
    for key, path in [('QGAUGEP1', PAYLOAD), ('H1760MJ1', BASIS)]:
        layout = LAYOUT[key]
        assert path.stat().st_size == layout['expected_bytes']
        assert digest(path) == layout['sha256']
    with BASIS.open('rb') as stream:
        stream.seek(8 + 2 * 1024 * 8)
        gamma = stream.read(11 * 1024)
        charge = stream.read(1024)
    assert len(gamma) == 11 * 1024 and len(charge) == 1024
    metric = [(a, b) for a in range(11) for b in range(a, 11)]
    assert len(metric) == 66
    metric_labels = [f'h_{a}_{b}' for a, b in metric]
    fermion_labels = [f'psi_{a}_{spin}' for a in range(11) for spin in range(32)]
    name = b'internal_bf_alpha0_metric_slice_v1'
    dhash = basis_hash('offshell11:fermion:v1', fermion_labels).encode()
    chash = basis_hash('offshell11:metric:v1', metric_labels).encode()
    terms = []
    checked = 0
    nonzero = 0
    with PAYLOAD.open('rb') as stream:
        assert stream.read(8) == b'QGAUGEP1'
        stream.seek(32)
        for row, (a, b) in enumerate(metric):
            for col in range(352):
                raw = stream.read(4)
                assert len(raw) == 4
                got = struct.unpack('<i', raw)[0]
                vector, spin = divmod(col, 32)
                def bilinear(axis):
                    hits = [(out, struct.unpack('b', gamma[axis * 1024 + out * 32 + spin:axis * 1024 + out * 32 + spin + 1])[0])
                            for out in range(32) if gamma[axis * 1024 + out * 32 + spin]]
                    assert len(hits) == 1
                    out, sign = hits[0]
                    if axis == 0:
                        sign = -sign
                    return sign * struct.unpack('b', charge[out:out + 1])[0]
                want = (bilinear(b) if vector == a else 0) + (bilinear(a) if vector == b else 0)
                assert got == want, (row, col, got, want)
                checked += 1
                if want:
                    nonzero += 1
                    encoded = f'Q:{want}/1'.encode()
                    terms.append(struct.pack('<QQ11HH', row, col, *([0] * 11), len(encoded)) + encoded)
    body = (b'OFF11MP1' + dhash + chash + struct.pack('<QQBBBiB', 352, 66, 0, 0, 1, 0, len(name))
            + name + struct.pack('<Q', len(terms)) + b''.join(terms))
    return body + hashlib.sha256(body).digest(), checked, nonzero, dhash.decode(), chash.decode()


def main():
    expected, checked, nonzero, dhash, chash = expected_bytes()
    actual = FIXTURE.read_bytes()
    assert actual == expected
    assert checked == 23_232 and nonzero == 121
    print(json.dumps({
        'schema': 'offshell11-bf-import-fixture-v1',
        'legacy_sha256': LAYOUT['QGAUGEP1']['sha256'],
        'basis_sha256': LAYOUT['H1760MJ1']['sha256'],
        'source_cells_checked': checked,
        'nonzero_terms': nonzero,
        'domain_hash': dhash,
        'codomain_hash': chash,
        'expected_entire_stream_matches': True,
        'fixture_sha256': hashlib.sha256(actual).hexdigest(),
        'fixture_bytes': len(actual),
        'scope': 'one metric BF charge slice in the internal formal convention; no source-phase or closure promotion',
    }, sort_keys=True, indent=2))


if __name__ == '__main__':
    main()
