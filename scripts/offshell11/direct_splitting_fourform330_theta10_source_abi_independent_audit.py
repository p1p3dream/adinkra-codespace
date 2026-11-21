#!/usr/bin/env python3
"""Replay all 19-term theta-ten physical source records from abstract seeds."""
from __future__ import annotations

import hashlib
import itertools
import json
import math
import struct
from fractions import Fraction
from pathlib import Path

import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta4_image as bridge
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as charge

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
OUT = BASE / 'theta10_19term_source_abi_independent_audit.json'
GROUPS = ((0, '84p', '84'), (1, '36', '36'),
          (1, '126', '126'), (2, '84n', '84'))


def sha(path):
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b''):
            digest.update(chunk)
    return digest.hexdigest()


def multiply(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def physical_spin_word(radical, active, maps):
    entries = [maps[0][i] for i in radical] + [maps[1][i] for i in active]
    indices = [i for i, _ in entries]
    sign = bridge.sign(indices)
    assert sign
    mask = sum(1 << i for i in indices)
    phase = (sign, 0)
    for _, value in entries:
        phase = multiply(phase, value)
    return mask, phase


def external_rows(label, branch):
    length = {'36': 2, '84': 3, '126': 4}[label]
    exts = list(itertools.combinations(range(9), length))
    lookup = {ext: i for i, ext in enumerate(exts)}
    form_ids = {form: i for i, form in enumerate(itertools.combinations(range(11), 4))}
    rows = [None] * len(exts)
    nonself = 0
    for ext in exts:
        opposite, metric = bridge.inverse_form_metric(ext)
        index = lookup[opposite]
        assert rows[index] is None
        rows[index] = [(form_ids[form], bridge.gaussian(metric * coeff))
                       for form, coeff in bridge.vector_transport(ext, branch).items()]
        nonself += opposite != ext
    assert all(row is not None for row in rows)
    return rows, nonself


def main():
    candidate_path = BASE / 'theta10_full_symbol_rank.json'
    candidate = json.loads(candidate_path.read_text())
    terms = candidate['scalar_normalized_kernel_witness']['support']
    denominator = math.lcm(*(den for _, _, den in terms))
    assert denominator == 23_950_080
    phase_path = ROOT / 'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g, c, _ = scalar.frame()
    maps = bridge.spinor_maps(g, c, phase, charge.charge_dual())
    report_groups = {}
    hashes = {str(p.relative_to(ROOT)): sha(p) for p in (candidate_path, phase_path)}
    for k, branch, label in GROUPS:
        highest_path = BASE / f'theta10_source_highest_fast_k{k}_{label}.json'
        if not highest_path.exists():
            highest_path = BASE / f'theta10_source_highest_k{k}_{label}.json'
        highest = json.loads(highest_path.read_text())
        basis = highest['basis']
        rows, nonself = external_rows(label, branch)
        group_terms = []
        for index, numerator, divisor in terms:
            kk, ll, bb, copy = candidate['source_labels'][index]
            if (kk, ll, bb) == (k, label, branch):
                value = Fraction(numerator, divisor) * denominator
                assert value.denominator == 1
                group_terms.append((copy, int(value)))
        path = BASE / f'theta10_19term_physical_k{k}_{branch}.bin'
        count = 0
        abstract_count = 0
        with path.open('rb') as handle:
            assert handle.read(8) == b'TH10PHY1'
            expected, = struct.unpack('<Q', handle.read(8))
            for copy, weight in group_terms:
                _, tensor = lowering.transport(label, [{'radical_degree': k, 'copy': copy,
                                                        'seed': basis[copy]}])
                assert len(tensor) == len(rows)
                for external_index, external_tensor in enumerate(tensor):
                    for radical, active, numerator, divisor in external_tensor[0]:
                        abstract_count += 1
                        coefficient = Fraction(numerator * weight * 4, divisor)
                        assert coefficient.denominator == 1
                        mask, spin_phase = physical_spin_word(radical, active, maps)
                        assert mask.bit_count() == 10 and (mask & 65535).bit_count() == k
                        for form, external_phase in rows[external_index]:
                            real, imag = multiply(spin_phase, external_phase)
                            expected_record = (form, mask, int(coefficient) * real,
                                               int(coefficient) * imag)
                            actual = struct.unpack('<IIii', handle.read(16))
                            assert actual == expected_record, (k, branch, copy, count, actual, expected_record)
                            count += 1
            assert count == expected and handle.read(1) == b''
        hashes[str(highest_path.relative_to(ROOT))] = sha(highest_path)
        hashes[str(path.relative_to(ROOT))] = sha(path)
        report_groups[f'{k}:{branch}'] = {
            'source_terms': len(group_terms), 'abstract_records': abstract_count,
            'physical_records': count, 'nonself_hodge_pairs': nonself,
            'all_binary_records_exact': True,
        }
        print(k, branch, count, flush=True)
    assert sum(x['physical_records'] for x in report_groups.values()) == 37_414_272
    report = {'schema': 'direct-splitting-fourform330-theta10-source-abi-independent-audit-v1',
              'passed': True, 'groups': report_groups,
              'total_physical_records': 37_414_272,
              'scope': 'All 19-term source records replayed in order from exact abstract highest seeds, lowering, Hodge-paired external coevaluation, physical spinor R·J and normalization. This reuses archived lowering and bridge primitives but independently assembles and compares every physical binary record. P320 action and momentum lift are separate.',
              'input_sha256': hashes}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
