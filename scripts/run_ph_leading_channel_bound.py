#!/usr/bin/env python3
"""Bind the leading-channel argument to the frozen all-order inventory."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import time

FACTOR_SHA = 'f5de31374dc2c29b7a55b9e1c892f78cf0a07dcad89f27e68d4859455d22723e'
UNIVERSAL_SHA = 'a77a36366e262a445134f61cf13989ad8f7102918bb5a8843d089da2f0d75108'
LABELS = {1: ['30000', '11000'], 2: ['40000', '21000', '02000'],
          3: ['50000', '31000', '12000'], 4: ['41000', '22000']}


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def weight(label):
    a = list(map(int, label))
    return [2 * sum(a[k:4]) + a[4] for k in range(5)]


def can_contain(highest, requested):
    # B5 simple-root cone, used only for weight scheduling and triangularity.
    return all(sum(highest[:k]) >= sum(requested[:k]) for k in range(1, 6))


def run(root):
    root = root.resolve()
    out = root / 'results/ph_leading_bound_v1'
    out.mkdir(parents=True, exist_ok=True)
    factor = root / 'results/adynkra_11d_common_parent_all_q_factor_producer.json'
    universal = root / 'results/q2_ph24_degree_correct_v1/source_snapshot/universal_covariant_inventory.json'
    if sha(factor) != FACTOR_SHA or sha(universal) != UNIVERSAL_SHA:
        raise ValueError('Inventory authority drift')
    jobs = [j for j in json.loads(factor.read_text())['job_inventory']['jobs']
            if j['kind'] == 2 and j['target_label'] == '20000']
    orders = {j['q']: j for j in json.loads(universal.read_text())['device_hom_inventory_computed_orders']
              if j['block'] == 1}
    if orders[0]['multiplicity'] != 2:
        raise ValueError('Leading order width')
    for q in range(1, 9):
        if sum(j['candidate_count'] for j in jobs if j['degree'] == q) != orders[q]['multiplicity']:
            raise ValueError(f'Independent inventory width mismatch at q={q}')
    cases = [{'q': 0, 'kind': 0, 'columns': 2, 'label': '20000', 'weight': [4, 0, 0, 0, 0]}]
    triangularity = []
    for q, labels in LABELS.items():
        remaining = [j for j in jobs if j['degree'] == q]
        for label in labels:
            selected = next(j for j in remaining if j['intermediate_label'] == label)
            if selected['expected_nullity'] != 1:
                raise ValueError('Selected target Hom space is not one dimensional')
            w = weight(label)
            remaining.remove(selected)
            for other in remaining:
                if can_contain(weight(other['intermediate_label']), w):
                    raise ValueError('An uneliminated source channel can reach this highest weight')
            triangularity.append({'q': q, 'selected': label,
                                  'absent_from_remaining': [j['intermediate_label'] for j in remaining]})
            kind = 0 if label == f'{q+2}0000' else 1 if label == f'{q}1000' else 2
            cases.append({'q': q, 'kind': kind, 'columns': selected['candidate_count'],
                          'label': label, 'system': selected['system_ordinal'], 'weight': w})
    plan = out / 'plan.tsv'
    plan.write_text(''.join(f"{c['q']}\t{c['kind']}\t{c['columns']}\t{c['weight'][0]}\t{c['weight'][1]}\n" for c in cases))
    binary = out / 'leading_bound'
    started = time.monotonic()
    outputs = []
    for name in ('device_report', 'replay_report'):
        result = out / f'{name}.json'
        with (out / f'{name}.log').open('w') as log:
            subprocess.run([str(binary), str(plan), str(result)], cwd=root, stdout=log,
                           stderr=subprocess.STDOUT, check=True)
        outputs.append(json.loads(result.read_text()))
    if outputs[0] != outputs[1] or not outputs[0]['passed']:
        raise ValueError('Exact replay mismatch')
    totals = {q: sum(c['columns'] for c in cases if c['q'] == q) for q in range(5)}
    if list(totals.values()) != [2, 11, 20, 19, 8]:
        raise ValueError('Leading channel totals')
    sources = ['cuda/ph_leading_channel_bound.cu', 'cuda/q2_ph24_physical_join.cu',
               'cuda/q2_ph24_sym2_highest.cu', 'cuda/common_parent_q2_dense_basis_cuda.cu',
               'cuda/common_parent_q2_recoupler_sparse_solver_cuda.cu',
               'cuda/common_parent_q2_recoupler_sparse_solver.cuh',
               'scripts/run_ph_leading_channel_bound.py']
    report = {
        'schema': 'ph-leading-channel-run-v1', 'passed': True,
        'wall_seconds_two_runs': time.monotonic() - started,
        'authorities': [{'path': str(p.relative_to(root)), 'sha256': sha(p)} for p in (factor, universal)],
        'sources': [{'path': p, 'sha256': sha(root / p)} for p in sources],
        'binary_sha256': sha(binary), 'plan_sha256': sha(plan),
        'cases': cases, 'triangularity': triangularity,
        'leading_coefficients_forced_zero_by_order': totals,
        'unresolved_lower_channel_widths_by_order': {q: orders[q]['multiplicity'] - totals[q] for q in totals},
        'artifacts': [{'path': str((out / f'{name}.json').relative_to(root)),
                       'sha256': sha(out / f'{name}.json')} for name in ('device_report', 'replay_report')],
        'scope': 'Declared fixed-weight direct spinor parent and h/psi equation only. The conclusion uses the highest-vector proof documented with this report, not an assembled differential.',
    }
    tmp = out / 'report.json.tmp'
    tmp.write_text(json.dumps(report, indent=2) + '\n')
    tmp.replace(out / 'report.json')
    print(json.dumps({'passed': True, 'forced_zero_by_order': totals,
                      'wall_seconds_two_runs': report['wall_seconds_two_runs']}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('root', type=Path)
    run(parser.parse_args().root)
