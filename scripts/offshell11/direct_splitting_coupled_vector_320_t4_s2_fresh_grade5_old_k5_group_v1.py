#!/usr/bin/env python3
"""Old-parent k5 image on the fresh s2 grade-five holdout."""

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
import direct_splitting_coupled_vector_320_t4_s1_k5_old_targeted4_image_v1 as prior_k5
import direct_splitting_coupled_vector_320_t4_s2_joint79_fresh_grade5_v1 as fresh
import direct_splitting_coupled_vector_320_t4_s4_mixed_full_replay_v1 as exact_source
import direct_splitting_coupled_vector_320_t4_s4_selected_defect_v1 as prior
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
DEFECT = BASE / 'coupled_vector_320_t4_s2_selected_defect_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('branch', choices=('36', '84p', '84n', '126'))
    parser.add_argument('start', type=int)
    parser.add_argument('stop', type=int)
    args = parser.parse_args()
    label = '84' if args.branch.startswith('84') else args.branch
    transport_path = BASE / f'coupled_vector_320_t4_s1_old_transport_k5_{label}_{args.start}_{args.stop}_v1.json'
    transport = json.loads(transport_path.read_text())
    assert transport['passed'] and transport['radical_degree'] == 5
    assert transport['external_type'] == label
    assert transport['copies'] == list(range(args.start, args.stop))
    payload_path = ROOT / transport['payload']
    assert sha(payload_path) == transport['payload_sha256']
    defect = json.loads(DEFECT.read_text())
    assert defect['passed'] and defect['selected_nonzero_target_keys'] == 1001231
    bindings = {Path(__file__), Path(fresh.__file__), DEFECT}
    keys, _, counts = fresh.holdout_keys(defect, bindings)
    assert len(keys) == counts['5'] == 96
    masks = {mask for _, _, mask in keys}
    allowed = {mask | (1 << beta) for mask in masks
               for beta in range(16) if not (mask >> beta) & 1}
    with gzip.open(payload_path, 'rt') as handle:
        rows = json.load(handle)['rows']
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
    exts = list(itertools.combinations(range(9), lowering.LENGTHS[label]))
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
        source, bound, included = prior_k5.filtered_exact_source(
            records, exts, transformed, spinor, allowed)
        out = defaultdict(lambda: [0, 0])
        forward = 0
        for (external, mask), pair in source.items():
            remaining = mask & 0xffff
            while remaining:
                bit = remaining & -remaining
                beta = bit.bit_length() - 1
                remaining ^= bit
                target = mask ^ bit
                if target not in masks:
                    continue
                orientation = -1 if (mask & (bit - 1)).bit_count() & 1 else 1
                for a, alpha, action in actions[external][beta]:
                    key = (a, alpha, target)
                    if key not in keys:
                        continue
                    re, im = prior.mul(pair, action)
                    slot = out[key]
                    slot[0] += orientation * re
                    slot[1] += orientation * im
                    forward += 1
        image = [[*key, *out[key]] for key in sorted(out) if any(out[key])]
        columns.append({'copy': copy, 'integer_source_scale': scale,
                        'filtered_source_keys': len(source),
                        'source_assembly_L1_bound': bound,
                        'included_abstract_records': included,
                        'targeted_forward_records': forward, 'rows': image})
        print('COPY', args.branch, copy, len(image), flush=True)
    stem = f'coupled_vector_320_t4_s2_fresh_grade5_old_k5_{args.branch}_{args.start}_{args.stop}_v1'
    receipt_path, image_path = BASE / f'{stem}.json', BASE / f'{stem}.json.gz'
    assert not receipt_path.exists() and not image_path.exists()
    with image_path.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s2-fresh-grade5-old-k5-payload-v1',
                                 'columns': columns}, separators=(',', ':')).encode())
    paths = (transport_path, payload_path,
             phase_path, Path(prior_k5.__file__), Path(exact_source.__file__),
             Path(prior.__file__), Path(old.__file__), Path(lowering.__file__),
             Path(sextic.__file__), Path(scalar.__file__), Path(cd.__file__))
    report = {
        'schema': 'coupled-vector-320-t4-s2-fresh-grade5-old-k5-v1',
        'passed': True, 'branch': args.branch,
        'copies': list(range(args.start, args.stop)), 'target_keys': len(keys),
        'nonzero_columns': sum(bool(item['rows']) for item in columns),
        'nonzero_rows_by_copy': [len(item['rows']) for item in columns],
        'payload': str(image_path.relative_to(ROOT)),
        'payload_sha256': sha(image_path),
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in set(paths) | bindings},
        'boundary': 'Old k5 images only on 96 s2 grade-five holdout coordinates. No lower-grade guard, all-selected, or full-target conclusion.',
    }
    receipt_path.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(receipt_path.relative_to(ROOT)),
                      'sha256': sha(receipt_path),
                      'nonzero_columns': report['nonzero_columns']}), flush=True)


if __name__ == '__main__':
    main()
