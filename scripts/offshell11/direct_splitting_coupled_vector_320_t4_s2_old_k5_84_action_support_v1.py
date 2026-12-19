#!/usr/bin/env python3
"""Source-independent action-support test for old k5 84 on the two guards."""

import hashlib
import itertools
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_scalar_gate as scalar

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
GRADE4 = BASE / 'coupled_vector_320_t4_s2_grade4_holdout_residual_v1.json'
GRADE5 = BASE / 'coupled_vector_320_t4_s2_joint79_fresh_grade5_full_residual_v1.json'
OUT = BASE / 'coupled_vector_320_t4_s2_old_k5_84_action_support_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    assert lowering.LENGTHS['84'] == 3
    forms = {}
    exts = itertools.combinations(range(9), 3)
    for branch in ('84p', '84n'):
        form_set = set()
        for ext in exts:
            form_set.update(old.vector_transport(ext, branch))
        forms[branch] = form_set
        exts = itertools.combinations(range(9), 3)
    assert forms['84p'] == forms['84n']
    g, c, h = scalar.frame()
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1]*9
    dual = [c @ x @ (-c) for x in gamma]
    actions = sextic.projected_actions(gamma, c, metric, dual)
    results = {}
    for grade, path, beta_range in ((4, GRADE4, range(16)),
                                    (5, GRADE5, range(16, 32))):
        receipt = json.loads(path.read_text())
        assert receipt['passed'] and len(receipt['residual_rows']) == 96
        keys = [tuple(row[:3]) for row in receipt['residual_rows']]
        opportunities = []
        for a, alpha, mask in keys:
            for beta in beta_range:
                if (mask >> beta) & 1:
                    continue
                for form in forms['84p']:
                    if any(x == a and y == alpha
                           for x, y, _ in actions[form][beta]):
                        opportunities.append([a, alpha, mask, beta, list(form)])
        results[str(grade)] = {
            'target_keys': len(keys),
            'candidate_action_records': len(opportunities),
            'first_opportunities': opportunities[:8],
        }
        print('GRADE', grade, len(opportunities), flush=True)
    report = {
        'schema': 'coupled-vector-320-t4-s2-old-k5-84-action-support-v1',
        'passed': True,
        'physical_forms_per_parity': len(forms['84p']),
        'results': results,
        'bindings': {str(path.relative_to(ROOT)): sha(path)
                     for path in (Path(__file__), Path(old.__file__),
                                  Path(lowering.__file__), Path(sextic.__file__),
                                  Path(scalar.__file__), GRADE4, GRADE5)},
        'boundary': ('Tests only whether any physical four-form action from the '
                     'old 84 transport can reach these 96 grade-four and 96 '
                     'grade-five target keys. Zero proves all old k5 84 copy '
                     'images vanish on the corresponding guard; nonzero '
                     'opportunities require copywise image evaluation.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'counts': {k: v['candidate_action_records']
                                 for k, v in results.items()}}), flush=True)


if __name__ == '__main__':
    main()
