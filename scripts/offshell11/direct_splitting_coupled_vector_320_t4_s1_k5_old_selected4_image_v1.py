#!/usr/bin/env python3
"""Exact selected grade-four image of one old theta-ten k5 channel."""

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
DEFECT = BASE/'coupled_vector_320_t4_s1_grade4_joint_selected_reduce_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('transport_receipt')
    parser.add_argument('branch', choices=('36', '84p', '84n', '126'))
    parser.add_argument('copy', type=int)
    args = parser.parse_args()
    transport_path = Path(args.transport_receipt).resolve()
    transport = json.loads(transport_path.read_text())
    assert transport['passed'] and transport['radical_degree'] == 5
    label = '84' if args.branch in ('84p', '84n') else args.branch
    assert transport['external_type'] == label
    assert args.copy in transport['copies']
    payload = ROOT/transport['payload']
    assert sha(payload) == transport['payload_sha256']
    defect = json.loads(DEFECT.read_text())
    assert defect['passed'] and defect['nonzero_selected_grade4_residual_keys'] == 44529
    defect_payload = ROOT/defect['payload']
    assert sha(defect_payload) == defect['payload_sha256']
    with gzip.open(defect_payload, 'rt') as handle:
        defect_keys = {tuple(row[:3]) for row in json.load(handle)['rows']}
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
    exts = list(itertools.combinations(range(9), lowering.LENGTHS[label]))
    transformed = {ext: old.vector_transport(ext, args.branch) for ext in exts}
    source, assembly_bound = exact_source.exact_source_column(records, exts,
                                                               transformed, spinor)
    out = defaultdict(lambda: [0, 0])
    forward_records = selected_records = 0
    for (ext, mask), source_pair in source.items():
        remaining = mask
        while remaining:
            bit = remaining & -remaining
            beta = bit.bit_length()-1
            remaining ^= bit
            target = mask ^ bit
            if (target & 0xffff).bit_count() != 4:
                continue
            orientation = -1 if (mask & (bit-1)).bit_count() & 1 else 1
            for a, alpha, action in actions[ext][beta]:
                forward_records += 1
                if not sextic.selected(a, alpha, target):
                    continue
                re, im = prior.mul(source_pair, action)
                slot = out[a, alpha, target]
                slot[0] += orientation*re
                slot[1] += orientation*im
                selected_records += 1
    image = [[a, alpha, mask, re, im]
             for (a, alpha, mask), (re, im) in sorted(out.items()) if re or im]
    start, stop = transport['copies'][0], transport['copies'][-1]+1
    stem = f'coupled_vector_320_t4_s1_k5_old_{args.branch}_copy{args.copy}_selected4_v1'
    receipt_path = BASE/f'{stem}.json'
    payload_path = BASE/f'{stem}.json.gz'
    assert not receipt_path.exists() and not payload_path.exists()
    with payload_path.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s1-k5-old-selected4-image-payload-v1',
                                 'rows': image}, separators=(',', ':')).encode())
    report = {
        'schema': 'coupled-vector-320-t4-s1-k5-old-selected4-image-v1',
        'passed': True,
        'branch': args.branch,
        'copy': args.copy,
        'transport_batch': [start, stop],
        'integer_source_scale': source_scale,
        'source_keys': len(source),
        'source_assembly_L1_bound': assembly_bound,
        'forward_records': forward_records,
        'selected_forward_records': selected_records,
        'visited_selected_grade4_target_keys': len(out),
        'nonzero_selected_grade4_image_keys': len(image),
        'nonzero_outside_recorded_residual_support': sum(tuple(row[:3]) not in defect_keys
                                                         for row in image),
        'payload': str(payload_path.relative_to(ROOT)),
        'payload_sha256': sha(payload_path),
        'bindings': {str(path.relative_to(ROOT)): sha(path)
                     for path in (transport_path, payload, DEFECT,
                                  defect_payload, phase_path, Path(__file__))},
        'boundary': 'One exact old-parent k5 image on the 1/32 selected grade-four target. A nonzero image does not alone solve the residual. Full target, source constraints and irreducibility remain open.',
    }
    receipt_path.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(receipt_path.relative_to(ROOT)),
                      'sha256': sha(receipt_path),
                      'nonzero': len(image),
                      'off_support': report['nonzero_outside_recorded_residual_support']}), flush=True)


if __name__ == '__main__':
    main()
