#!/usr/bin/env python3
"""Independent binary ABI, integer bound, and complete zero-output audit."""
from __future__ import annotations

import gzip
import hashlib
import json
import struct
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
OUT = BASE / 'theta10_19term_gpu_independent_audit.json'
GROUPS = ('k0_84p', 'k1_36', 'k1_126', 'k2_84n')


def sha(path):
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b''):
            digest.update(chunk)
    return digest.hexdigest()


def audit_action():
    path = BASE / 'theta8_leading_projected_actions.bin'
    with path.open('rb') as handle:
        assert handle.read(8) == b'TH8ACT01'
        assert struct.unpack('<III', handle.read(12)) == (330, 32, 11)
        peak = 0
        count = 0
        while block := handle.read(4 * (1 << 16)):
            assert len(block) % 4 == 0
            for a, alpha, re, im in struct.iter_unpack('<BBbb', block):
                assert a < 11 and alpha < 32
                peak = max(peak, abs(re) + abs(im))
                count += 1
        assert count == 330 * 32 * 11
    return path, peak


def audit_sources():
    results = {}
    paths = {}
    for group in GROUPS:
        path = BASE / f'theta10_19term_physical_{group}.bin'
        k = int(group[1])
        count = 0
        peak = 0
        with path.open('rb') as handle:
            assert handle.read(8) == b'TH10PHY1'
            expected, = struct.unpack('<Q', handle.read(8))
            while count < expected:
                block = handle.read(16 * min(1 << 17, expected - count))
                assert len(block) % 16 == 0 and block
                for form, mask, re, im in struct.iter_unpack('<IIii', block):
                    assert form < 330 and mask.bit_count() == 10
                    assert (mask & 65535).bit_count() == k
                    assert not (re and im)
                    peak = max(peak, abs(re) + abs(im))
                    count += 1
            assert handle.read(1) == b''
        assert count == expected
        results[group] = {'records': count, 'max_abs': peak, 'radical_degree': k}
        paths[str(path.relative_to(ROOT))] = sha(path)
    return results, paths


def audit_outputs():
    results = {}
    paths = {}
    for grade in range(3):
        path = BASE / f'j{grade}_gpu_256.bin.gz'
        count = 0
        previous = -1
        first = last = None
        with gzip.open(path, 'rb') as handle:
            header = handle.read(16)
            assert header[:8] == b'TH10OUT1'
            expected, = struct.unpack('<Q', header[8:])
            while count < expected:
                block = handle.read(24 * min(1 << 16, expected - count))
                assert len(block) % 24 == 0 and block
                for key, real, imag in struct.iter_unpack('<Qqq', block):
                    assert previous < key
                    previous = key
                    a, alpha, mask = key >> 37, (key >> 32) & 31, key & 0xffffffff
                    assert a < 11 and alpha < 32
                    assert mask.bit_count() == 9
                    assert (mask & 65535).bit_count() == grade
                    assert real == imag == 0
                    if first is None:
                        first = key
                    last = key
                    count += 1
            assert handle.read(1) == b''
        assert count == expected
        results[str(grade)] = {'keys': count, 'first': first, 'last': last, 'nonzero': 0}
        paths[str(path.relative_to(ROOT))] = sha(path)
    return results, paths


def main():
    action_path, action_peak = audit_action()
    sources, source_paths = audit_sources()
    outputs, output_paths = audit_outputs()
    assert action_peak == 7
    assert sum(row['records'] for row in sources.values()) == 37_414_272
    assert [outputs[str(j)]['keys'] for j in range(3)] == [104_896, 1_655_808, 9_683_520]
    bounds = {}
    for grade in range(3):
        eligible = [x for x in sources.values() if x['radical_degree'] in (grade, grade + 1)]
        total = sum(x['records'] for x in eligible)
        peak = max(x['max_abs'] for x in eligible)
        bound = total * peak * 10 * 11 * action_peak
        assert bound < 2**63
        bounds[str(grade)] = bound
    report = {
        'schema': 'direct-splitting-fourform330-theta10-gpu-independent-audit-v1',
        'passed': True,
        'source_abi': sources,
        'action_peak_gaussian_abs': action_peak,
        'target_outputs': outputs,
        'atomic_absolute_bounds_i64': bounds,
        'scope': 'All physical input records and all sorted GPU output records parsed independently. Zero outputs, key coverage, source ABI, and conservative i64 bounds verified. GPU action implementation, physical source construction, and Lorentz-covariant full symbol require separate audits.',
        'input_sha256': {str(action_path.relative_to(ROOT)): sha(action_path), **source_paths, **output_paths},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
