#!/usr/bin/env python3
"""Classify the remaining target Hom quotients without expanding source maps."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import time


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def run(root):
    root = root.resolve()
    out = root / 'results/ph_null_remainder_v1'
    out.mkdir(parents=True, exist_ok=True)
    dependencies = []
    leading_path = root / 'results/ph_leading_bound_v1/report.json'
    leading = json.loads(leading_path.read_text())
    for name in ('ph_leading_bound_v1', 'ph_null_bound_v1'):
        p = root / f'results/{name}/report.json'
        report = json.loads(p.read_text())
        if not report['passed']:
            raise ValueError('Dependency failed')
        for item in report['artifacts']:
            if sha(root / item['path']) != item['sha256']:
                raise ValueError('Dependency result drift')
        dependencies.append({'path': str(p.relative_to(root)), 'sha256': sha(p)})
    factor = root / leading['authorities'][0]['path']
    if sha(factor) != leading['authorities'][0]['sha256']:
        raise ValueError('Inventory drift')
    jobs = [j for j in json.loads(factor.read_text())['job_inventory']['jobs']
            if j['kind'] == 2 and j['target_label'] == '20000']
    rows = [[0, 2, 0, 0, 0, 0, 2, 1]]
    rows.extend([j['degree'], *map(int, j['intermediate_label']),
                 j['candidate_count'], j['expected_nullity']] for j in jobs)
    plan = out / 'plan.tsv'
    plan.write_text(''.join('\t'.join(map(str, row)) + '\n' for row in rows))
    binary = out / 'null_remainder'
    started = time.monotonic()
    values = []
    for name in ('device_report', 'replay_report'):
        result = out / f'{name}.json'
        with (out / f'{name}.log').open('w') as log:
            subprocess.run([str(binary), str(plan), str(result)], cwd=root, stdout=log,
                           stderr=subprocess.STDOUT, check=True)
        values.append(json.loads(result.read_text()))
    if values[0] != values[1] or not values[0]['passed']:
        raise ValueError('Exact replay mismatch')
    negative_tests = []
    for name, column, replacement in [('wrong_degree', 0, 9), ('unknown_channel', 1, 9), ('zero_hom', 7, 0)]:
        changed = [r[:] for r in rows]
        changed[0][column] = replacement
        bad_plan = out / f'{name}.tsv'
        bad_plan.write_text(''.join('\t'.join(map(str, r)) + '\n' for r in changed))
        with (out / f'{name}.log').open('w') as log:
            completed = subprocess.run([str(binary), str(bad_plan), str(out / f'{name}.json')],
                                       cwd=root, stdout=log, stderr=subprocess.STDOUT)
        if completed.returncode == 0:
            raise ValueError('Bad metadata accepted')
        negative_tests.append({'case': name, 'rejected': True})
    channels = values[0]['channels']
    totals = {k: sum(c[k] for c in channels) for k in
              ('width', 'leading_forced_zero', 'null_curvature_zero_dimensions', 'scalar_null_curvature_dimensions')}
    if list(totals.values()) != [132, 60, 64, 8]:
        raise ValueError('Classification totals')
    per_order = {q: {k: sum(c[k] for c in channels if c['q'] == q) for k in totals} for q in range(9)}
    report = {
        'schema': 'ph-null-remainder-run-v1', 'passed': True,
        'wall_seconds_including_replay_and_negative_tests': time.monotonic() - started,
        'dependencies': dependencies, 'inventory_sha256': sha(factor),
        'source_sha256': sha(root / 'cuda/ph_null_remainder.cu'),
        'runner_sha256': sha(Path(__file__)), 'binary_sha256': sha(binary),
        'plan_sha256': sha(plan), 'totals': totals, 'by_order': per_order,
        'negative_tests': negative_tests,
        'artifacts': [{'path': str((out / f'{name}.json').relative_to(root)),
                       'sha256': sha(out / f'{name}.json')} for name in ('device_report', 'replay_report')],
        'conclusion': 'Under the documented inventory-bound leading-channel proof, every remaining null-curvature image is transverse-scalar. The declared h/psi-compatible parent cannot surject onto the 44 transverse-traceless graviton polarizations at nonzero null momentum.',
        'boundary': 'Scoped obstruction to a physically faithful section in the frozen direct spinor, fixed-weight, specified-target class. Not irreducibility, not arbitrary-parent nonexistence, and not a global zero-curvature theorem.',
        'remaining_scalar_combinations_are_solutions': False,
        'frozen_basis_coordinates_of_scalar_quotients_computed': False,
    }
    tmp = out / 'report.json.tmp'
    tmp.write_text(json.dumps(report, indent=2) + '\n')
    tmp.replace(out / 'report.json')
    print(json.dumps({'passed': True, 'totals': totals, 'scope': 'null spin-two image obstruction'}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('root', type=Path)
    run(parser.parse_args().root)
