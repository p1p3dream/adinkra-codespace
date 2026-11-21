#!/usr/bin/env python3
"""Audit every full grade-three group against its sealed 1/256 restriction."""

import gzip
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s1_grade2_old_k3_probe_v1 as probe
import direct_splitting_coupled_vector_320_t4_s1_grade3_joint_selected_reduce_v1 as selected_reduce

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT = BASE/'coupled_vector_320_t4_s1_grade3_joint_full_restriction_audit_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path):
    receipt = json.loads(path.read_text())
    assert receipt['passed']
    payload = ROOT/receipt['payload']
    assert sha(payload) == receipt['payload_sha256']
    with gzip.open(payload, 'rt') as handle:
        rows = json.load(handle)['rows']
    return receipt, payload, rows


def main():
    assert not OUT.exists()
    bindings = [Path(__file__), Path(probe.__file__),
                Path(selected_reduce.__file__)]
    stats = []
    for k, branch, start, stop in selected_reduce.GROUPS:
        stem = f'coupled_vector_320_t4_s1_grade3_joint_k{k}_{branch}_{start}_{stop}'
        full_path = BASE/f'{stem}_full_v1.json'
        selected_path = BASE/f'{stem}_selected_v1.json'
        full, full_payload, full_rows = load(full_path)
        selected, selected_payload, selected_rows = load(selected_path)
        assert full['k'] == selected['k'] == k
        assert full['branch'] == selected['branch'] == branch
        assert full['group'] == selected['group'] == [start, stop]
        assert full['copies'] == selected['copies']
        assert full['source_terms'] == selected['source_terms']
        assert full['source_keys'] == selected['source_keys']
        assert full['forward_records'] == selected['forward_records']
        assert full['integer_scale_of_joint_solution'] == selected['integer_scale_of_joint_solution']
        assert full['joint_solution_denominator'] == selected['joint_solution_denominator']
        restricted = [row for row in full_rows
                      if probe.probe_selected(row[0], row[1], row[2])]
        assert restricted == selected_rows
        bindings.extend((full_path, full_payload, selected_path, selected_payload))
        stats.append({'k': k, 'branch': branch, 'group': [start, stop],
                      'full_nonzero_keys': len(full_rows),
                      'selected_nonzero_keys': len(restricted)})
        print('checked', k, branch, start, stop, len(full_rows),
              len(restricted), flush=True)
        del full_rows, selected_rows, restricted
    report = {
        'schema': 'coupled-vector-320-t4-s1-grade3-joint-full-restriction-audit-v1',
        'passed': True,
        'groups': len(stats),
        'full_nonzero_image_keys_sum': sum(x['full_nonzero_keys'] for x in stats),
        'selected_nonzero_image_keys_sum': sum(x['selected_nonzero_keys'] for x in stats),
        'stats': stats,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'Full group images restrict exactly to previously sealed 1/256 images. This audit alone does not establish the full summed residual.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'groups': len(stats)}), flush=True)


if __name__ == '__main__':
    main()
