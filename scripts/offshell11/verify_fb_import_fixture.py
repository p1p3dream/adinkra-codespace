#!/usr/bin/env python3
"""Independent full-byte control for the bounded legacy six_FB/6 import."""
import hashlib
import json
import struct

from verify_bf_import_fixture import ROOT, PAYLOAD, BASIS, LAYOUT, digest, basis_hash

FIXTURE = ROOT / 'docs/11d-offshell-work/P01/fb-p0-alpha0-metric-div6.off11'


def expected_bytes():
    for key, path in [('QGAUGEP1', PAYLOAD), ('H1760MJ1', BASIS)]:
        layout = LAYOUT[key]
        assert path.stat().st_size == layout['expected_bytes']
        assert digest(path) == layout['sha256']
    with BASIS.open('rb') as stream:
        stream.seek(8 + 2 * 1024 * 8)
        gamma = stream.read(11 * 1024)
    assert len(gamma) == 11 * 1024
    metric = [(a, b) for a in range(11) for b in range(a, 11)]
    metric_labels = [f'h_{a}_{b}' for a, b in metric]
    fermion_labels = [f'psi_{a}_{spin}' for a in range(11) for spin in range(32)]
    name = b'internal_fb_p0_alpha0_metric_div6_v1'
    dhash = basis_hash('offshell11:metric:v1', metric_labels).encode()
    chash = basis_hash('offshell11:fermion:v1', fermion_labels).encode()
    terms = []
    checked = 0
    nonzero = 0
    half_integral = 0

    def action(axis, spin):
        hits = [(out, struct.unpack('b', gamma[axis * 1024 + out * 32 + spin:axis * 1024 + out * 32 + spin + 1])[0])
                for out in range(32) if gamma[axis * 1024 + out * 32 + spin]]
        assert len(hits) == 1
        return hits[0]

    with PAYLOAD.open('rb') as stream:
        assert stream.read(8) == b'QGAUGEP1'
        stream.seek(10_407_968)
        for row in range(352):
            vector, spin = divmod(row, 32)
            for col in range(231):
                raw = stream.read(4)
                assert len(raw) == 4
                got = struct.unpack('<i', raw)[0]
                if col >= 66:
                    continue
                pair = metric[col]
                want = 0
                for j in range(1, 11):
                    if tuple(sorted((vector, j))) == pair:
                        mid, sign_j = action(j, 0)
                        out, sign_0 = action(0, mid)
                        if out == spin:
                            want -= 3 * sign_j * sign_0
                assert got == want, (row, col, got, want)
                checked += 1
                if want:
                    nonzero += 1
                    assert abs(want) == 3
                    half_integral += 1
                    encoded = f'Q:{want // 3}/2'.encode()
                    terms.append(struct.pack('<QQ11HH', row, col, *([1] + [0] * 10), len(encoded)) + encoded)
    body = (b'OFF11MP1' + dhash + chash + struct.pack('<QQBBBiB', 66, 352, 0, 0, 1, 1, len(name))
            + name + struct.pack('<Q', len(terms)) + b''.join(terms))
    return body + hashlib.sha256(body).digest(), checked, nonzero, half_integral


def main():
    expected, checked, nonzero, half_integral = expected_bytes()
    actual = FIXTURE.read_bytes()
    assert actual == expected
    assert checked == 23_232 and nonzero == 110 and half_integral == nonzero
    print(json.dumps({
        'schema': 'offshell11-fb-import-fixture-v1',
        'legacy_sha256': LAYOUT['QGAUGEP1']['sha256'],
        'basis_sha256': LAYOUT['H1760MJ1']['sha256'],
        'source_cells_checked': checked,
        'nonzero_terms': nonzero,
        'half_integral_terms_after_div6': half_integral,
        'expected_entire_stream_matches': True,
        'fixture_sha256': hashlib.sha256(actual).hexdigest(),
        'fixture_bytes': len(actual),
        'scope': 'one metric six_FB charge/momentum slice with explicit division by 6; no closure promotion',
    }, sort_keys=True, indent=2))


if __name__ == '__main__':
    main()
