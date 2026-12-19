#!/usr/bin/env python3
"""Check singleton sampled k4 nulls on full grade three and selected grade four."""

import argparse
import gzip
import hashlib
import itertools
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s4_mixed_full_replay_v1 as exact_source
import direct_splitting_coupled_vector_320_t4_s4_selected_defect_v1 as prior
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
KERNEL = BASE/'coupled_vector_320_t4_s1_grade3_k4_84_kernel_v1.json'
GROUPS = ((0, 3), (3, 8), (8, 12), (12, 16),
          (16, 20), (20, 24), (24, 28), (28, 32))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('copy', type=int, choices=(11, 16))
    args = parser.parse_args()
    kernel = json.loads(KERNEL.read_text())
    assert kernel['passed']
    assert any(direction['terms'] == [[args.copy, 1]]
               for direction in kernel['branches']['84p']['directions'])
    start, stop = next((start, stop) for start, stop in GROUPS
                       if start <= args.copy < stop)
    transport_path = BASE/f'coupled_vector_320_t4_s1_old_transport_k4_84_{start}_{stop}_v1.json'
    transport = json.loads(transport_path.read_text())
    assert transport['passed'] and transport['radical_degree'] == 4
    payload = ROOT/transport['payload']
    assert sha(payload) == transport['payload_sha256']
    with gzip.open(payload, 'rt') as handle:
        rows = json.load(handle)['rows']
    j = transport['copies'].index(args.copy)
    source_scale = 1
    for row in rows:
        for item in row[j]:
            source_scale = math.lcm(source_scale, item[3])
    records = exact_source.combine(rows, [(j, source_scale)])
    assert all(item[3] == 1 for row in records for item in row)
    phase_path = ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    projected = sextic.projected_actions(gamma, c, metric, dual_gamma)
    actions = {ext: [[(a, alpha, old.gaussian(value))
                      for a, alpha, value in row] for row in action_rows]
               for ext, action_rows in projected.items()}
    exts = list(itertools.combinations(range(9), lowering.LENGTHS['84']))
    transformed = {ext: old.vector_transport(ext, '84p') for ext in exts}
    source, assembly_bound = exact_source.exact_source_column(records, exts,
                                                               transformed, spinor)
    full3 = defaultdict(lambda: [0, 0])
    selected4 = defaultdict(lambda: [0, 0])
    forward3 = forward4 = selected4_records = 0
    for (ext, mask), source_pair in source.items():
        remaining = mask
        while remaining:
            bit = remaining & -remaining
            beta = bit.bit_length()-1
            remaining ^= bit
            target = mask ^ bit
            grade = (target & 0xffff).bit_count()
            if grade not in (3, 4):
                continue
            orientation = -1 if (mask & (bit-1)).bit_count() & 1 else 1
            for a, alpha, action in actions[ext][beta]:
                if grade == 3:
                    forward3 += 1
                    slot = full3[a, alpha, target]
                else:
                    forward4 += 1
                    if not sextic.selected(a, alpha, target):
                        continue
                    selected4_records += 1
                    slot = selected4[a, alpha, target]
                re, im = prior.mul(source_pair, action)
                slot[0] += orientation*re
                slot[1] += orientation*im
    full3_nonzero_count = 0
    first_nonzero_grade3 = []
    for (a, alpha, mask), (re, im) in full3.items():
        if re or im:
            full3_nonzero_count += 1
            if len(first_nonzero_grade3) < 8:
                first_nonzero_grade3.append([a, alpha, mask, re, im])
    selected4_nonzero = [[a, alpha, mask, re, im]
                         for (a, alpha, mask), (re, im) in sorted(selected4.items())
                         if re or im]
    stem = f'coupled_vector_320_t4_s1_k4_84p_copy{args.copy}_full3_selected4_v1'
    out = BASE/f'{stem}.json'
    payload_path = BASE/f'{stem}.json.gz'
    assert not out.exists() and not payload_path.exists()
    with payload_path.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s1-k4-84p-singleton-full3-selected4-payload-v1',
                                 'grade4_rows': selected4_nonzero},
                                separators=(',', ':')).encode())
    report = {
        'schema': 'coupled-vector-320-t4-s1-k4-84p-singleton-full3-selected4-v1',
        'passed': True,
        'copy': args.copy,
        'integer_source_scale': source_scale,
        'source_keys': len(source),
        'source_assembly_L1_bound': assembly_bound,
        'grade3_forward_records': forward3,
        'grade4_forward_records': forward4,
        'selected_grade4_forward_records': selected4_records,
        'visited_full_grade3_target_keys': len(full3),
        'nonzero_full_grade3_image_keys': full3_nonzero_count,
        'full_grade3_image_zero': full3_nonzero_count == 0,
        'first_nonzero_grade3': first_nonzero_grade3,
        'visited_selected_grade4_target_keys': len(selected4),
        'nonzero_selected_grade4_image_keys': len(selected4_nonzero),
        'payload': str(payload_path.relative_to(ROOT)),
        'payload_sha256': sha(payload_path),
        'bindings': {str(path.relative_to(ROOT)): sha(path)
                     for path in (KERNEL, transport_path, payload, phase_path,
                                  Path(__file__))},
        'boundary': 'One old k4 singleton direction only. Full grade-three zero is required before treating its selected grade-four image as a guarded correction. Other k4 nulls and k5 are separate.',
    }
    out.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(out.relative_to(ROOT)),
                      'sha256': sha(out), 'full3_zero': full3_nonzero_count == 0,
                      'grade4_nonzero': len(selected4_nonzero)}), flush=True)


if __name__ == '__main__':
    main()
