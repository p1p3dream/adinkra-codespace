#!/usr/bin/env python3
"""Exact fresh grade-two guard for the fixed lower-order s2 candidate."""

import gzip
import hashlib
import json
import sys
from collections import defaultdict
from fractions import Fraction
from math import lcm
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s2_joint79_fresh_grade4_v1 as fresh
import direct_splitting_coupled_vector_320_t4_s4_mixed_full_replay_v1 as exact_source
import direct_splitting_coupled_vector_320_t4_s1_k4_old_targeted4_image_v1 as filtered
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
OUT = BASE / 'coupled_vector_320_t4_s2_joint79_fresh_grade2_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    solution = json.loads(fresh.SOLUTION.read_text())
    delta = json.loads(fresh.DELTA.read_text())
    defect = json.loads(fresh.DEFECT.read_text())
    assert solution['passed'] and solution['tested_projection_zero']
    assert delta['passed'] and delta['exact_guard_zero']
    assert defect['passed'] and defect['selected_nonzero_target_keys'] == 1001231
    coefficients = defaultdict(Fraction)
    base_common = solution['common_integer_multiplier']
    for term in solution['nonzero_terms']:
        coefficients[term['label']] += Fraction(*term['coefficient'])
    for term in delta['terms']:
        coefficients[term['label']] += Fraction(*term['coefficient']) / base_common
    common = lcm(*(value.denominator for value in coefficients.values()))
    bindings = {Path(__file__), Path(fresh.__file__), fresh.SOLUTION, fresh.DELTA,
                fresh.DEFECT, fresh.OLD_GRADE2, Path(exact_source.__file__),
                Path(filtered.__file__), Path(old.__file__),
                Path(sextic.__file__), Path(scalar.__file__), Path(cd.__file__)}
    payload = ROOT / defect['payload']
    assert sha(payload) == defect['payload_sha256']
    bindings.add(payload)
    with gzip.open(payload, 'rt') as handle:
        rows = json.load(handle)['rows']
    old_grade2 = json.loads(fresh.OLD_GRADE2.read_text())
    old_payload = ROOT / old_grade2['payload']
    assert old_grade2['passed'] and sha(old_payload) == old_grade2['payload_sha256']
    bindings.add(old_payload)
    with gzip.open(old_payload, 'rt') as handle:
        old_rows = json.load(handle)['columns']
    excluded = {tuple(row[:3]) for col in old_rows for row in col['rows']}
    assert len(excluded) == 9105
    grade2 = [row for row in rows if (row[2] & 0xffff).bit_count() == 2]
    assert len(grade2) == 73326
    stride = max(1, len(grade2) // 128)
    chosen = [row for i, row in enumerate(grade2)
              if i % stride == 7 and tuple(row[:3]) not in excluded][:96]
    assert len(chosen) == 96
    keys = {tuple(row[:3]) for row in chosen}
    assert len(keys) == 96
    baseline = {tuple(row[:3]): tuple(row[3:]) for row in chosen}
    masks = {mask for _, _, mask in keys}
    allowed = {mask | (1 << beta) for mask in masks
               for beta in range(32) if not mask >> beta & 1}
    phase_path = ROOT / 'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    bindings.add(phase_path)
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1] * 9
    dual = [c @ x @ (-c) for x in gamma]
    projected = sextic.projected_actions(gamma, c, metric, dual)
    actions = {ext: [[(a, alpha, old.gaussian(value))
                      for a, alpha, value in row] for row in action_rows]
               for ext, action_rows in projected.items()}
    out = defaultdict(lambda: [0, 0])
    stats = [fresh.old_group(2, '84p', 0, 13, coefficients, common, spinor,
                             actions, allowed, keys, masks, out, bindings)]
    for branch, groups in (('36', ((0, 15),)),
                           ('126', ((0, 5), (5, 10), (10, 15),
                                    (15, 20), (20, 23)))):
        for start, stop in groups:
            stats.append(fresh.old_group(3, branch, start, stop, coefficients,
                                         common, spinor, actions, allowed,
                                         keys, masks, out, bindings))
    nonzero = []
    for key in sorted(keys):
        value = (out[key][0] + common * baseline[key][0],
                 out[key][1] + common * baseline[key][1])
        if any(value):
            nonzero.append([*key, *value])
    report = {
        'schema': 'coupled-vector-320-t4-s2-joint79-fresh-grade2-v1',
        'passed': True,
        'exact_zero': not nonzero,
        'target_keys': len(keys),
        'nonzero_keys': len(nonzero),
        'first_nonzero': nonzero[:8],
        'integer_source_multiplier': common,
        'groups': stats,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': ('Independent 96-key grade-two direct-source replay of the '
                     'fixed 105-plus-65-term correction. Higher k5/k6 terms '
                     'cannot reach grade two. A pass is not global closure; '
                     'a failure rejects this fixed lower-order source only.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'nonzero_keys': len(nonzero)}), flush=True)


if __name__ == '__main__':
    main()
