#!/usr/bin/env python3
"""Exact full projected grade-three fourth defect from normalized cubic sources."""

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
import direct_splitting_coupled_vector_320_theta2_third_full_forward_v1 as fixed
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
SELECTED = BASE/'coupled_vector_320_t4_s1_selected_defect_v1.json'
OUT = BASE/'coupled_vector_320_t4_s1_grade3_full_defect_v1.json'
PAYLOAD = OUT.with_suffix('.json.gz')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def mul(a, b):
    return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    manifest = json.loads(MANIFEST.read_text())
    assert manifest['passed']
    high = json.loads(HIGHEST.read_text())
    assert high['passed']
    scale = 840*math.lcm(manifest['common_denominator_by_coefficient']['0'],
                         manifest['common_denominator_by_coefficient']['1'])
    grouped = defaultdict(list)
    for power, axis in ((0, 'w1'), (1, 'v1')):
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
    cache = {}
    bindings = {MANIFEST, HIGHEST, phase_path, Path(__file__),
                Path(exact_source.__file__), Path(fixed.__file__),
                Path(probe.__file__)}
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
                if axis == 'w1':
                    rows, receipt_path, payload_path = fixed.theta8_rows(k, label, copy, cache)
                    bindings.update((receipt_path, payload_path))
                else:
                    rows = probe.transport_rows(1, k, branch, copy, cache, bindings)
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
                    if (target & 0xffff).bit_count() != 3:
                        continue
                    product = mul(source_pair, pvalue)
                    for a, alpha, action in actions[ext][beta]:
                        forward_records += 1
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
              'source', len(source), 'full_grade3_keys', len(out), flush=True)
        del source
    rows = [[a, alpha, mask, re, im]
            for (a, alpha, mask), (re, im) in sorted(out.items()) if re or im]
    selected = json.loads(SELECTED.read_text())
    assert selected['passed'] and selected['integer_scale_relative_to_literal_U2'] == scale
    selected_payload = ROOT/selected['payload']
    assert sha(selected_payload) == selected['payload_sha256']
    with gzip.open(selected_payload, 'rt') as handle:
        selected_rows = [row for row in json.load(handle)['rows']
                         if (row[2] & 0xffff).bit_count() == 3]
    full_selected = [row for row in rows if sextic.selected(row[0], row[1], row[2])]
    assert full_selected == selected_rows
    bindings.update((SELECTED, selected_payload))
    grades = Counter((mask & 0xffff).bit_count() for _, _, mask, _, _ in rows)
    assert set(grades) <= {1, 2, 3, 4, 5}
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s1-grade3-full-defect-payload-v1',
                                 'integer_scale_relative_to_literal_U2': scale,
                                 'rows': rows}, separators=(',', ':')).encode())
    report = {'schema': 'coupled-vector-320-t4-s1-grade3-full-defect-v1',
              'passed': True, 'integer_scale_relative_to_literal_U2': scale,
              'source_terms': sum(len(terms) for terms in grouped.values()),
              'merged_groups': len(grouped), 'source_keys': source_keys,
              'forward_records': forward_records,
              'full_grade3_forward_records': selected_records,
              'full_grade3_target_keys_visited': len(out),
              'full_grade3_nonzero_target_keys': len(rows),
              'selected_grade3_restriction_matches_prior': True,
              'selected_grade3_nonzero_target_keys': len(selected_rows),
              'nonzero_by_radical_grade': dict(sorted(grades.items())),
              'exact_integer_source_and_target': True,
              'stats': stats, 'payload': str(PAYLOAD.relative_to(ROOT)),
              'payload_sha256': sha(PAYLOAD),
              'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
              'boundary': 'Full projected grade-three t4s1 defect for normalized certified cubic sources. Corrections, other grades, source constraints and irreducibility are not covered.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'keys': len(rows), 'grades': dict(sorted(grades.items()))}), flush=True)


if __name__ == '__main__':
    main()
