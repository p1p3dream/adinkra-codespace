#!/usr/bin/env python3
"""Exact selected fourth defect from the normalized s2 and s3 cubic sources."""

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
import direct_splitting_coupled_vector_320_t4_s2_selected_defect_v1 as s2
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
OUT = BASE/'coupled_vector_320_t4_s3_selected_defect_v1.json'
PAYLOAD = OUT.with_suffix('.json.gz')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def transport_rows(power, k, branch, copy, cache, bindings):
    if power == 2:
        return s2.transport_rows(power, k, branch, copy, cache, bindings)
    assert power == 3 and (k, branch) in ((6, '84p'), (7, '36'), (7, '126'))
    key = (k, branch, copy)
    if key in cache:
        return cache[key]
    dual_k = 8-k
    if branch == '84p':
        pattern = 'theta8_transport_k2_84_*.json'
    else:
        pattern = f'coupled_third_old_theta8_transport_k1_{branch}_v1.json'
    choices = []
    for path in BASE.glob(pattern):
        receipt = json.loads(path.read_text())
        if (receipt['passed'] and receipt['k'] == dual_k and
                copy in receipt['copies']):
            choices.append((path, receipt))
    assert len(choices) == 1, (power, k, branch, copy, choices)
    receipt_path, receipt = choices[0]
    payload = ROOT/receipt['payload']
    assert sha(payload) == receipt['payload_sha256']
    payload_cache = cache.setdefault('__payloads__', {})
    if payload not in payload_cache:
        with gzip.open(payload, 'rt') as handle:
            payload_cache[payload] = json.load(handle)['rows']
    rows = [[[active, radical, value, denominator]
             for radical, active, value, denominator in row[receipt['copies'].index(copy)]]
            for row in payload_cache[payload]]
    cache[key] = rows
    bindings.update((receipt_path, payload))
    return rows


def mul(a, b):
    return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    manifest = json.loads(MANIFEST.read_text())
    assert manifest['passed']
    high = json.loads(HIGHEST.read_text())
    assert high['passed']
    scale = 840*math.lcm(manifest['common_denominator_by_coefficient']['2'],
                         manifest['common_denominator_by_coefficient']['3'])
    grouped = defaultdict(list)
    for power, axis in ((2, 'w1'), (3, 'v1')):
        for *label, numerator, denominator in manifest['terms'][str(power)]:
            assert scale % denominator == 0
            kind, k = label[:2]
            branch = label[2] if kind == 'old' else label[3]
            grouped[axis, kind, k, branch].append((label, numerator*(scale//denominator)))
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
    cache = {2: {}, 3: {}}
    bindings = {MANIFEST, HIGHEST, phase_path, Path(__file__),
                Path(exact_source.__file__), Path(probe.__file__), Path(s2.__file__)}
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
                power = 2 if axis == 'w1' else 3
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
                    product = mul(source_pair, pvalue)
                    for a, alpha, action in actions[ext][beta]:
                        forward_records += 1
                        if not sextic.selected(a, alpha, target):
                            continue
                        re, im = mul(product, action)
                        row = out[a, alpha, target]
                        row[0] += orientation*re
                        row[1] += orientation*im
                        selected_records += 1
        stats.append({'axis': axis, 'kind': kind, 'radical_degree': k,
                      'branch': branch, 'merged_terms': len(terms),
                      'source_keys': len(source),
                      'source_assembly_L1_bound': source_bound})
        print('group', index, '/', len(grouped), axis, kind, k, branch,
              'source', len(source), 'selected_keys', len(out), flush=True)
        del source
    rows = [[a, alpha, mask, re, im]
            for (a, alpha, mask), (re, im) in sorted(out.items()) if re or im]
    grades = Counter((mask & 0xffff).bit_count() for _, _, mask, _, _ in rows)
    assert set(grades) <= set(range(9))
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s3-selected-defect-payload-v1',
                                 'integer_scale_relative_to_literal_U2': scale,
                                 'rows': rows}, separators=(',', ':')).encode())
    report = {'schema': 'coupled-vector-320-t4-s3-selected-defect-v1',
              'passed': True, 'integer_scale_relative_to_literal_U2': scale,
              'source_terms': sum(len(terms) for terms in grouped.values()),
              'merged_groups': len(grouped), 'source_keys': source_keys,
              'forward_records': forward_records,
              'selected_forward_records': selected_records,
              'selected_target_keys_visited': len(out),
              'selected_nonzero_target_keys': len(rows),
              'selected_nonzero_by_radical_grade': dict(sorted(grades.items())),
              'exact_integer_source_and_target': True,
              'stats': stats, 'payload': str(PAYLOAD.relative_to(ROOT)),
              'payload_sha256': sha(PAYLOAD),
              'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
              'boundary': 'Selected t4s3 defect for normalized certified cubic sources. No fourth correction, full target equality, source constraints or irreducibility is claimed.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'keys': len(rows), 'grades': dict(sorted(grades.items()))}), flush=True)


if __name__ == '__main__':
    main()
