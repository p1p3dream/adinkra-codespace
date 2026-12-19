#!/usr/bin/env python3
"""Exact unselected grade-three defect of the normalized cubic source."""

import gzip
import hashlib
import itertools
import json
import math
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s2_selected_defect_v1 as selected_defect
import direct_splitting_coupled_vector_320_t4_s4_mixed_full_replay_v1 as source_ops
import direct_splitting_coupled_vector_320_t4_s4_selected_defect_v1 as arithmetic
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
MANIFEST = BASE / 'coupled_vector_320_t4_cubic_source_manifest_v1.json'
SELECTED = BASE / 'coupled_vector_320_t4_s2_selected_defect_v1.json'
OUT = BASE / 'coupled_vector_320_t4_s2_grade3_full_target_defect_v1.json'
PAYLOAD = BASE / 'coupled_vector_320_t4_s2_grade3_full_target_defect_v1.json.gz'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    manifest = json.loads(MANIFEST.read_text())
    selected = json.loads(SELECTED.read_text())
    assert manifest['passed'] and selected['passed']
    scale = 840 * math.lcm(
        manifest['common_denominator_by_coefficient']['1'],
        manifest['common_denominator_by_coefficient']['2'])
    grouped = defaultdict(list)
    for power, axis in ((1, 'w1'), (2, 'v1')):
        for kind, k, branch, copy, numerator, denominator in manifest['terms'][str(power)]:
            if k not in (2, 3):
                continue
            assert kind == 'old' and branch in ('84p', '36', '126')
            assert scale % denominator == 0
            grouped[axis, k, branch].append(
                (power, copy, numerator * (scale // denominator)))
    assert len(grouped) == 6
    assert sum(map(len, grouped.values())) == 70
    phase_path = ROOT / 'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1] * 9
    dual = [c @ x @ (-c) for x in gamma]
    projected = sextic.projected_actions(gamma, c, metric, dual)
    actions = {ext: [[(a, alpha, old.gaussian(value))
                      for a, alpha, value in row] for row in action_rows]
               for ext, action_rows in projected.items()}
    momentum = {'v1': c @ g[1], 'w1': c @ g[6]}
    paction = {name: [[(rho, old.gaussian(complex(matrix[beta, rho])))
                       for rho in range(32) if matrix[beta, rho]]
                      for beta in range(32)]
               for name, matrix in momentum.items()}
    out = defaultdict(lambda: [0, 0])
    cache = {1: {}, 2: {}}
    bindings = {Path(__file__), MANIFEST, SELECTED, phase_path,
                Path(selected_defect.__file__), Path(source_ops.__file__),
                Path(arithmetic.__file__), Path(old.__file__),
                Path(lowering.__file__), Path(sextic.__file__),
                Path(scalar.__file__), Path(cd.__file__)}
    source_keys = forward = 0
    stats = []
    for axis, k, branch in sorted(grouped):
        family = '84' if branch.startswith('84') else branch
        exts = list(itertools.combinations(range(9), lowering.LENGTHS[family]))
        transformed = {ext: old.vector_transport(ext, branch) for ext in exts}
        combined = [defaultdict(Fraction) for _ in exts]
        for power, copy, weight in grouped[axis, k, branch]:
            rows = selected_defect.transport_rows(
                power, k, branch, copy, cache[power], bindings)
            assert len(rows) == len(exts)
            for slot, row in enumerate(rows):
                for radical, active, numerator, denominator in row:
                    combined[slot][tuple(radical), tuple(active)] += (
                        weight * Fraction(numerator, denominator))
        records = [[[list(radical), list(active), value.numerator, value.denominator]
                    for (radical, active), value in sorted(row.items()) if value]
                   for row in combined]
        assert all(item[3] == 1 for row in records for item in row)
        source, bound = source_ops.exact_source_column(
            records, exts, transformed, spinor)
        assert all((mask & 0xffff).bit_count() == k for _, mask in source)
        source_keys += len(source)
        axis_forward = 0
        for (ext, mask), pair in source.items():
            for beta, momentum_row in enumerate(paction[axis]):
                for rho, pvalue in momentum_row:
                    bit = 1 << rho
                    if mask & bit:
                        continue
                    target = mask | bit
                    if (target & 0xffff).bit_count() != 3:
                        continue
                    orientation = -1 if (mask & (bit - 1)).bit_count() & 1 else 1
                    product = arithmetic.mul(pair, pvalue)
                    for a, alpha, action in actions[ext][beta]:
                        re, im = arithmetic.mul(product, action)
                        slot = out[a, alpha, target]
                        slot[0] += orientation * re
                        slot[1] += orientation * im
                        forward += 1
                        axis_forward += 1
        stats.append({'axis': axis, 'k': k, 'branch': branch,
                      'merged_terms': len(grouped[axis, k, branch]),
                      'source_keys': len(source), 'source_bound': bound,
                      'grade3_forward_records': axis_forward,
                      'target_keys_total': len(out)})
        print('GROUP', axis, k, branch, len(source), axis_forward,
              len(out), flush=True)
        del source, records, combined

    selected_payload = ROOT / selected['payload']
    assert sha(selected_payload) == selected['payload_sha256']
    bindings.add(selected_payload)
    with gzip.open(selected_payload, 'rt') as handle:
        selected_rows = json.load(handle)['rows']
    expected = {tuple(row[:3]): tuple(row[3:]) for row in selected_rows
                if (row[2] & 0xffff).bit_count() == 3}
    assert len(expected) == 213162
    observed_selected_nonzero = {
        key: tuple(pair) for key, pair in out.items()
        if sextic.selected(*key) and any(pair)}
    assert observed_selected_nonzero == expected
    nonzero = 0
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(b'{"schema":"coupled-vector-320-t4-s2-grade3-full-target-defect-payload-v1","rows":[')
            for key, pair in out.items():
                if not any(pair):
                    continue
                if nonzero:
                    gz.write(b',')
                gz.write(json.dumps([*key, *pair], separators=(',', ':')).encode())
                nonzero += 1
            gz.write(b']}')
    report = {
        'schema': 'coupled-vector-320-t4-s2-grade3-full-target-defect-v1',
        'passed': True, 'integer_scale_relative_to_literal_U2': scale,
        'merged_source_terms': 70, 'source_keys': source_keys,
        'grade3_forward_records': forward,
        'target_keys_visited': len(out), 'nonzero_target_keys': nonzero,
        'selected_nonzero_crosscheck_keys': len(expected),
        'selected_nonzero_crosscheck_equal': True,
        'payload': str(PAYLOAD.relative_to(ROOT)),
        'payload_sha256': sha(PAYLOAD), 'groups': stats,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': ('Complete unselected grade-three defect from the 70 k2/k3 '
                     'cubic source terms. Higher-k terms cannot reach grade three '
                     'because the defect action adds a theta position. This '
                     'does not include fourth-order correction sources.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'target_keys_visited': len(out),
                      'nonzero_target_keys': nonzero}), flush=True)


if __name__ == '__main__':
    main()
