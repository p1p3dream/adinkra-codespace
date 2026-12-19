#!/usr/bin/env python3
"""Selected grade-nine spill of the exact grade-eight correction."""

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
TRANSPORT = BASE/'coupled_vector_320_t4_theta10_old_transport_k9_36_0_3_v1.json'
OUT = BASE/'coupled_vector_320_t4_s4_grade9_spill_v1.json'
PAYLOAD = BASE/'coupled_vector_320_t4_s4_grade9_spill_v1.json.gz'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    screen = json.loads(SCREEN.read_text())
    transport = json.loads(TRANSPORT.read_text())
    assert screen['passed'] and transport['passed']
    terms = [item for item in screen['exact_solution_terms'] if item[1] == 9]
    assert len(terms) == 1 and terms[0][2:4] == ['36', 0]
    _, _, _, copy, numerator, denominator = terms[0]
    assert denominator == 1
    transport_payload = ROOT/transport['payload']
    assert sha(transport_payload) == transport['payload_sha256']
    with gzip.open(transport_payload, 'rt') as handle:
        abstract = json.load(handle)['rows']
    records = [row[transport['copies'].index(copy)] for row in abstract]
    phase_path = ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g, c, h = defect_code.scalar.frame()
    spinor = defect_code.prior.spinor_maps(g, c, phase, defect_code.cd.charge_dual())
    max_spin = max(defect_code.bound.norm(complex(*value))
                   for block in spinor for _, value in block)
    assembly = defect_code.bound.source_bound(records, '36', 10, max_spin)
    assert assembly['source_L1_accumulation_bound'] < 2**53
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    actions = defect_code.sextic.projected_actions(gamma, c, metric, dual_gamma)
    action_pairs = {ext: [[(a, alpha, defect_code.prior.gaussian(value))
                           for a, alpha, value in row] for row in rows]
                    for ext, rows in actions.items()}
    exts = list(itertools.combinations(range(9), defect_code.lower.LENGTHS['36']))
    transformed = {ext: defect_code.prior.vector_transport(ext, '36') for ext in exts}
    source = defect_code.prior.source_column(records, exts, transformed, spinor)
    out = defaultdict(lambda: [0, 0])
    forward_records = selected_records = 0
    for (ext, mask), value in source.items():
        source_pair = defect_code.prior.gaussian(value)
        remaining = mask >> 16
        while remaining:
            low_bit = remaining & -remaining
            beta = low_bit.bit_length()-1+16
            remaining ^= low_bit
            bit = 1 << beta
            orientation = -1 if (mask & (bit-1)).bit_count() & 1 else 1
            target = mask ^ bit
            for a, alpha, action in action_pairs[ext][beta]:
                forward_records += 1
                if not defect_code.sextic.selected(a, alpha, target):
                    continue
                selected_records += 1
                re, im = defect_code.mul(source_pair, action)
                row = out[a, alpha, target]
                row[0] += numerator*orientation*re
                row[1] += numerator*orientation*im
    rows = [[a, alpha, mask, re, im]
            for (a, alpha, mask), (re, im) in sorted(out.items()) if re or im]
    assert all((mask & 0xffff).bit_count() == 9 for _, _, mask, _, _ in rows)
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s4-grade9-spill-payload-v1',
                                 'integer_scale': 1, 'rows': rows},
                                separators=(',', ':')).encode())
    report = {'schema': 'coupled-vector-320-t4-s4-grade9-spill-v1',
              'passed': True, 'source_terms': 1,
              'source_records': len(source), 'forward_records': forward_records,
              'selected_forward_records': selected_records,
              'visited_selected_grade9_keys': len(out),
              'nonzero_selected_grade9_spill_keys': len(rows),
              'source_assembly_L1_bound': assembly['source_L1_accumulation_bound'],
              'exact_integer_target_accumulation': True,
              'payload': str(PAYLOAD.relative_to(ROOT)),
              'payload_sha256': sha(PAYLOAD),
              'bindings': {str(path.relative_to(ROOT)): sha(path)
                           for path in (SCREEN, TRANSPORT, transport_payload,
                                        phase_path, Path(__file__))},
              'boundary': 'Selected full grade-nine spill from the one grade-nine old correction term. Other source channels may cancel it; no full fourth-order lift is claimed.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'nonzero_selected_grade9': len(rows), 'visited': len(out)}))


if __name__ == '__main__':
    main()
