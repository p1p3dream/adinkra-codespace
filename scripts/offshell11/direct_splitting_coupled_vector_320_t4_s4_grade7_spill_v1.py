#!/usr/bin/env python3
"""Full selected-row grade-seven spill of the exact grade-eight correction."""

import gzip
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s4_selected_defect_v1 as defect_code

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
SCREEN = BASE/'coupled_vector_320_t4_s4_old_grade8_screen_v1.json'
DEFECT = BASE/'coupled_vector_320_t4_s4_selected_defect_merged_v1.json'
TRANSPORT = BASE/'coupled_vector_320_t4_theta10_old_transport_k8_84_0_13_v1.json'
OUT = BASE/'coupled_vector_320_t4_s4_grade7_spill_v1.json'
PAYLOAD = BASE/'coupled_vector_320_t4_s4_grade7_spill_v1.json.gz'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    screen = json.loads(SCREEN.read_text())
    defect = json.loads(DEFECT.read_text())
    transport = json.loads(TRANSPORT.read_text())
    assert screen['passed'] and screen['outcome'] == 'old-parent-selected-grade8-solution'
    assert defect['passed'] and transport['passed']
    assert screen['exact_selected_residual_zero']
    transport_payload = ROOT/transport['payload']
    defect_payload = ROOT/defect['payload']
    assert sha(transport_payload) == transport['payload_sha256']
    assert sha(defect_payload) == defect['payload_sha256']
    with gzip.open(transport_payload, 'rt') as handle:
        abstract = json.load(handle)['rows']
    with gzip.open(defect_payload, 'rt') as handle:
        defect_rows = json.load(handle)['rows']
    source_terms = [item for item in screen['exact_solution_terms'] if item[1] == 8]
    assert len(source_terms) == 9 and all(item[2] == '84p' for item in source_terms)
    assert len(screen['exact_solution_terms']) == 10
    assert screen['exact_solution_terms'][-1][1:4] == [9, '36', 0]
    scale = 12
    assert all(scale % item[-1] == 0 for item in source_terms)
    phase_path = ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g, c, h = defect_code.scalar.frame()
    spinor = defect_code.prior.spinor_maps(g, c, phase, defect_code.cd.charge_dual())
    max_spin = max(defect_code.bound.norm(complex(*value))
                   for block in spinor for _, value in block)
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    actions = defect_code.sextic.projected_actions(gamma, c, metric, dual_gamma)
    action_pairs = {ext: [[(a, alpha, defect_code.prior.gaussian(value))
                           for a, alpha, value in row] for row in rows]
                    for ext, rows in actions.items()}
    exts = list(itertools.combinations(range(9), defect_code.lower.LENGTHS['84']))
    transformed = {ext: defect_code.prior.vector_transport(ext, '84p') for ext in exts}
    source = defaultdict(lambda: [0, 0])
    raw_source_records = 0
    max_assembly_bound = 0
    for step, (_, k, branch, copy, numerator, denominator) in enumerate(source_terms, 1):
        assert k == 8 and branch == '84p'
        index = transport['copies'].index(copy)
        records = [row[index] for row in abstract]
        assembly = defect_code.bound.source_bound(records, branch, 10, max_spin)
        max_assembly_bound = max(max_assembly_bound, assembly['source_L1_accumulation_bound'])
        assert assembly['source_L1_accumulation_bound'] < 2**53
        column = defect_code.prior.source_column(records, exts, transformed, spinor)
        factor = numerator*(scale//denominator)
        raw_source_records += len(column)
        for key, value in column.items():
            re, im = defect_code.prior.gaussian(value)
            row = source[key]
            row[0] += factor*re
            row[1] += factor*im
        print('source', step, '/', len(source_terms), 'column', len(column),
              'combined', len(source), flush=True)
        del column
    source = {key: tuple(value) for key, value in source.items() if value[0] or value[1]}
    out = defaultdict(lambda: [0, 0])
    for a, alpha, mask, re, im in defect_rows:
        if (mask & 0xffff).bit_count() == 7:
            out[a, alpha, mask] = [scale*re, scale*im]
    initial_keys = len(out)
    forward_records = selected_records = 0
    for (ext, mask), value in source.items():
        remaining = mask & 0xffff
        while remaining:
            bit = remaining & -remaining
            beta = bit.bit_length()-1
            remaining ^= bit
            orientation = -1 if (mask & (bit-1)).bit_count() & 1 else 1
            target = mask ^ bit
            for a, alpha, action in action_pairs[ext][beta]:
                forward_records += 1
                if not defect_code.sextic.selected(a, alpha, target):
                    continue
                selected_records += 1
                re, im = defect_code.mul(value, action)
                row = out[a, alpha, target]
                row[0] += orientation*re
                row[1] += orientation*im
    rows = [[a, alpha, mask, re, im]
            for (a, alpha, mask), (re, im) in sorted(out.items()) if re or im]
    assert all((mask & 0xffff).bit_count() == 7 for _, _, mask, _, _ in rows)
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s4-grade7-spill-payload-v1',
                                 'integer_scale': scale*defect['common_integer_scale'],
                                 'selection_rule': 'splitmix64 target key residue zero modulo 32',
                                 'rows': rows}, separators=(',', ':')).encode())
    report = {'schema': 'coupled-vector-320-t4-s4-grade7-spill-v1',
              'passed': True,
              'initial_grade7_defect_keys': initial_keys,
              'source_terms': len(source_terms),
              'raw_source_records': raw_source_records,
              'merged_source_records': len(source),
              'forward_records': forward_records,
              'selected_forward_records': selected_records,
              'visited_selected_grade7_keys': len(out),
              'nonzero_selected_grade7_residual_keys': len(rows),
              'source_assembly_L1_bound': max_assembly_bound,
              'exact_integer_target_accumulation': True,
              'additional_integer_scale': scale,
              'payload': str(PAYLOAD.relative_to(ROOT)),
              'payload_sha256': sha(PAYLOAD),
              'bindings': {str(path.relative_to(ROOT)): sha(path)
                           for path in (SCREEN, DEFECT, TRANSPORT,
                                        defect_payload, transport_payload,
                                        phase_path, Path(__file__))},
              'boundary': 'Selected full grade-seven spill after the exact selected grade-eight old correction. Grade-eight off-sample and all other grades remain untested.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'nonzero_selected_grade7': len(rows), 'visited': len(out)}))


if __name__ == '__main__':
    main()
