#!/usr/bin/env python3
"""Exact old-k4 images on the 96 new s2 grade-four holdout coordinates."""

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
import direct_splitting_coupled_vector_320_t4_s2_candidate_holdout_v1 as holdout
import direct_splitting_coupled_vector_320_t4_s1_k4_old_targeted4_image_v1 as filtered
import direct_splitting_coupled_vector_320_t4_s4_mixed_full_replay_v1 as exact_source
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
DEFECT = BASE/'coupled_vector_320_t4_s2_selected_defect_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('branch', choices=('36', '126'))
    parser.add_argument('start', type=int)
    parser.add_argument('stop', type=int)
    args = parser.parse_args()
    transport_path = BASE/(f'coupled_vector_320_t4_s1_old_transport_k4_'
                           f'{args.branch}_{args.start}_{args.stop}_v1.json')
    transport = json.loads(transport_path.read_text())
    assert transport['passed'] and transport['copies'] == list(range(args.start, args.stop))
    assert transport['radical_degree'] == 4 and transport['external_type'] == args.branch
    payload = ROOT/transport['payload']
    assert sha(payload) == transport['payload_sha256']
    defect = json.loads(DEFECT.read_text())
    bindings = {Path(__file__), transport_path, payload,
                Path(holdout.__file__), Path(filtered.__file__),
                Path(exact_source.__file__)}
    keys, _, counts = holdout.holdout_keys(defect, bindings)
    keys = {key for key in keys if (key[2] & 0xffff).bit_count() == 4}
    assert len(keys) == counts['4'] == 96
    masks = {mask for _, _, mask in keys}
    allowed = {mask | (1 << beta) for mask in masks
               for beta in range(32) if not (mask >> beta) & 1}
    with gzip.open(payload, 'rt') as handle:
        rows = json.load(handle)['rows']
    phase_path = ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    bindings.add(phase_path)
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual = [c @ x @ (-c) for x in gamma]
    projected = sextic.projected_actions(gamma, c, metric, dual)
    actions = {ext: [[(a, alpha, old.gaussian(value))
                      for a, alpha, value in row] for row in action_rows]
               for ext, action_rows in projected.items()}
    exts = list(itertools.combinations(range(9), lowering.LENGTHS[args.branch]))
    transformed = {ext: old.vector_transport(ext, args.branch) for ext in exts}
    columns = []
    for copy in range(args.start, args.stop):
        j = transport['copies'].index(copy)
        scale = 1
        for row in rows:
            for item in row[j]:
                scale = math.lcm(scale, item[3])
        records = exact_source.combine(rows, [(j, scale)])
        assert all(item[3] == 1 for row in records for item in row)
        source, bound, included = filtered.filtered_exact_source(
            records, exts, transformed, spinor, allowed)
        out = defaultdict(lambda: [0, 0])
        forward = holdout.image(out, source, actions, keys, masks)
        image = [[*key, *out[key]] for key in sorted(out) if any(out[key])]
        columns.append({'copy': copy, 'integer_source_scale': scale,
                        'source_keys': len(source), 'included_records': included,
                        'source_assembly_L1_bound': bound,
                        'forward_records': forward, 'rows': image})
        print('COPY', args.branch, copy, len(image), flush=True)
    stem = (f'coupled_vector_320_t4_s2_grade4_holdout_k4_old_'
            f'{args.branch}_{args.start}_{args.stop}_v1')
    receipt_path, image_path = BASE/f'{stem}.json', BASE/f'{stem}.json.gz'
    assert not receipt_path.exists() and not image_path.exists()
    with image_path.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s2-grade4-holdout-k4-old-group-payload-v1',
                                 'columns': columns}, separators=(',', ':')).encode())
    report = {
        'schema': 'coupled-vector-320-t4-s2-grade4-holdout-k4-old-group-v1',
        'passed': True, 'branch': args.branch, 'copies': list(range(args.start, args.stop)),
        'holdout_keys': len(keys), 'nonzero_columns': sum(bool(col['rows']) for col in columns),
        'nonzero_rows_by_copy': [len(col['rows']) for col in columns],
        'source_keys': sum(col['source_keys'] for col in columns),
        'forward_records': sum(col['forward_records'] for col in columns),
        'payload': str(image_path.relative_to(ROOT)), 'payload_sha256': sha(image_path),
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'Individual old-k4 images on 96 s2 grade-four holdout coordinates. No lower-grade guard, all-selected target or full target is claimed.',
    }
    receipt_path.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(receipt_path.relative_to(ROOT)),
                      'sha256': sha(receipt_path),
                      'nonzero_columns': report['nonzero_columns']}), flush=True)


if __name__ == '__main__':
    main()
