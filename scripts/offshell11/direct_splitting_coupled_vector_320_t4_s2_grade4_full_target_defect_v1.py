#!/usr/bin/env python3
"""Exact full-target grade-four defect from the normalized cubic source."""

import gzip
import hashlib
import itertools
import json
import math
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s4_mixed_full_replay_v1 as exact_source
import direct_splitting_coupled_vector_320_transverse_third_offsample_probe_v1 as probe
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
MANIFEST = BASE/'coupled_vector_320_t4_cubic_source_manifest_v1.json'
HIGHEST = BASE/'coupled_vector_320_theta8_highest_k4_scalar_v1.json'
SELECTED = BASE/'coupled_vector_320_t4_s2_selected_defect_v1.json'
OUT = BASE/'coupled_vector_320_t4_s2_grade4_full_target_defect_v1.json'
PAYLOAD = OUT.with_suffix('.json.gz')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def transport_rows(power, k, branch, copy, cache, bindings):
    direct = list(BASE.glob(f'coupled_transverse_third_s{power}_selected_k{k}_*.json'))
    if direct:
        return probe.transport_rows(power, k, branch, copy, cache, bindings)
    assert power == 2 and k == 2 and branch == '84p'
    key = (k, branch, copy)
    if key in cache:
        return cache[key]
    choices = []
    for path in BASE.glob('theta8_transport_k2_84_*.json'):
        receipt = json.loads(path.read_text())
        if receipt['passed'] and receipt['k'] == k and copy in receipt['copies']:
            choices.append((path, receipt))
    assert len(choices) == 1, (power, k, branch, copy, choices)
    receipt_path, receipt = choices[0]
    payload = ROOT/receipt['payload']
    assert sha(payload) == receipt['payload_sha256']
    payload_cache = cache.setdefault('__payloads__', {})
    if payload not in payload_cache:
        with gzip.open(payload, 'rt') as handle:
            payload_cache[payload] = json.load(handle)['rows']
    rows = [row[receipt['copies'].index(copy)] for row in payload_cache[payload]]
    cache[key] = rows
    bindings.update((receipt_path, payload))
    return rows


def mul(a, b):
    return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    manifest = json.loads(MANIFEST.read_text())
    assert manifest['passed']
    selected = json.loads(SELECTED.read_text())
    assert selected['passed']
    high = json.loads(HIGHEST.read_text())
    assert high['passed']
    scale = 840*math.lcm(manifest['common_denominator_by_coefficient']['1'],
                         manifest['common_denominator_by_coefficient']['2'])
    grouped = defaultdict(list)
    for power, axis in ((1, 'w1'), (2, 'v1')):
        for *label, numerator, denominator in manifest['terms'][str(power)]:
            assert scale % denominator == 0
            kind, k = label[:2]
            if k not in (3, 4):
                continue
            branch = label[2] if kind == 'old' else label[3]
            grouped[axis, kind, k, branch].append((label, numerator*(scale//denominator)))
    assert len(grouped) == 11
    assert sum(map(len, grouped.values())) == 107
    phase_path = ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    old_actions = sextic.projected_actions(gamma, c, metric, dual_gamma)
    vector_actions = {}
    for leg in (0, 1):
        raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        raw[leg] = c.astype(complex)
        projected, _ = jet.project(raw, dual_gamma, metric)
        vector_actions[leg] = [[(a, alpha, old.gaussian(projected[a][alpha, beta]))
                                for a in range(11) for alpha in range(32)
                                if projected[a][alpha, beta]] for beta in range(32)]
    actions = {ext: [[(a, alpha, old.gaussian(value))
                      for a, alpha, value in row] for row in rows]
               for ext, rows in old_actions.items()}
    actions.update(vector_actions)
    momentum = {'v1': c@g[1], 'w1': c@g[6]}
    paction = {name: [[(rho, old.gaussian(complex(matrix[beta, rho])))
                       for rho in range(32) if matrix[beta, rho]]
                      for beta in range(32)]
               for name, matrix in momentum.items()}
    out = defaultdict(lambda: [0, 0])
    cache = {1: {}, 2: {}}
    bindings = {MANIFEST, HIGHEST, SELECTED, phase_path, Path(__file__),
                Path(exact_source.__file__), Path(probe.__file__)}
    source_keys = forward_records = selected_records = 0
    stats = []
    for index, ((axis, kind, k, branch), terms) in enumerate(sorted(grouped.items()), 1):
        if kind == 'old':
            label = branch[:2] if branch.startswith('84') else branch
            exts = list(itertools.combinations(range(9), lowering.LENGTHS[label]))
            transformed = {ext: old.vector_transport(ext, branch) for ext in exts}
        else:
            assert kind == 'scalar' and k == 4 and branch in (0, 1)
            exts = [()]
            transformed = {(): {branch: 1}}
        combined = [defaultdict(Fraction) for _ in exts]
        for source_label, weight in terms:
            if kind == 'old':
                copy = source_label[3]
                power = 1 if axis == 'w1' else 2
                rows = transport_rows(power, k, branch, copy,
                                      cache[power], bindings)
            else:
                copy = source_label[2]
                rows = [[[radical, active, coefficient, 1]
                         for radical, active, coefficient in high['basis'][copy]]]
            assert len(rows) == len(exts)
            for slot, row in enumerate(rows):
                for radical, active, numerator, denominator in row:
                    combined[slot][tuple(radical), tuple(active)] += weight*Fraction(numerator, denominator)
        records = [[[list(radical), list(active), value.numerator, value.denominator]
                    for (radical, active), value in sorted(row.items()) if value]
                   for row in combined]
        assert all(item[3] == 1 for row in records for item in row)
        source, source_bound = exact_source.exact_source_column(records, exts,
                                                                 transformed, spinor)
        source_keys += len(source)
        for (ext, mask), source_pair in source.items():
            for beta, momentum_row in enumerate(paction[axis]):
                for rho, pvalue in momentum_row:
                    bit = 1 << rho
                    if mask & bit:
                        continue
                    orientation = -1 if (mask & (bit-1)).bit_count() & 1 else 1
                    target = mask | bit
                    if (target & 0xffff).bit_count() != 4:
                        continue
                    product = mul(source_pair, pvalue)
                    for a, alpha, action in actions[ext][beta]:
                        forward_records += 1
                        re, im = mul(product, action)
                        row = out[a, alpha, target]
                        row[0] += orientation*re
                        row[1] += orientation*im
                        selected_records += sextic.selected(a, alpha, target)
        stats.append({'axis': axis, 'kind': kind, 'radical_degree': k,
                      'branch': branch, 'merged_terms': len(terms),
                      'source_keys': len(source),
                      'source_assembly_L1_bound': source_bound})
        print('group', index, '/', len(grouped), axis, kind, k, branch,
              'source', len(source), 'target_keys', len(out), flush=True)
        del source
    selected_payload = ROOT/selected['payload']
    assert sha(selected_payload) == selected['payload_sha256']
    bindings.add(selected_payload)
    with gzip.open(selected_payload, 'rt') as handle:
        selected_rows = json.load(handle)['rows']
    expected = {tuple(row[:3]): tuple(row[3:]) for row in selected_rows
                if (row[2] & 0xffff).bit_count() == 4}
    assert len(expected) == 357058
    observed = {key: tuple(pair) for key, pair in out.items()
                if sextic.selected(*key) and any(pair)}
    assert observed == expected
    del selected_rows, expected, observed
    nonzero = 0
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(b'{"schema":"coupled-vector-320-t4-s2-grade4-full-target-defect-payload-v1","rows":[')
            for key, pair in out.items():
                if not any(pair):
                    continue
                if nonzero:
                    gz.write(b',')
                gz.write(json.dumps([*key, *pair], separators=(',', ':')).encode())
                nonzero += 1
            gz.write(b']}')
    report = {'schema': 'coupled-vector-320-t4-s2-grade4-full-target-defect-v1',
              'passed': True, 'integer_scale_relative_to_literal_U2': scale,
              'source_terms': sum(len(terms) for terms in grouped.values()),
              'merged_groups': len(grouped), 'source_keys': source_keys,
              'forward_records': forward_records,
              'selected_forward_records': selected_records,
              'target_keys_visited': len(out),
              'nonzero_target_keys': nonzero,
              'selected_nonzero_crosscheck_keys': 357058,
              'selected_nonzero_crosscheck_equal': True,
              'exact_integer_source_and_target': True,
              'stats': stats, 'payload': str(PAYLOAD.relative_to(ROOT)),
              'payload_sha256': sha(PAYLOAD),
              'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
              'boundary': 'Complete unselected grade-four defect from the 107 grade-three/four cubic source terms. Higher or lower radical source degrees cannot reach this grade. No fourth-order correction, source constraint or irreducibility result is claimed.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'target_keys_visited': len(out),
                      'nonzero_target_keys': nonzero}), flush=True)


if __name__ == '__main__':
    main()
