#!/usr/bin/env python3
"""Replay the known superspace and gauge benchmarks plus the volume controls."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import time


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def run(root):
    root = root.resolve()
    join_path = root / 'results/h_spinor_1760_physical_join_v1/report.json'
    join = json.loads(join_path.read_text())
    if not join['passed']:
        raise ValueError('Physical join failed')
    for artifact in join['artifacts']:
        if sha(root / artifact['path']) != artifact['sha256']:
            raise ValueError('Physical join artifact drift')
    basis = root / 'results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin'
    suites = [
        ('fourd_chiral_splitting_benchmark_v1', 'benchmark', [], ['cuda/fourd_chiral_splitting_benchmark.cu']),
        ('fourd_supergravity_gauge_benchmark_v1', 'benchmark', [],
         ['cuda/fourd_supergravity_gauge_benchmark.cu', 'cuda/fourd_chiral_splitting_benchmark.cu']),
        ('supersymmetry_volume_projector_v1', 'volume_projector', [str(basis)],
         ['cuda/supersymmetry_volume_projector.cu', 'cuda/fourd_chiral_splitting_benchmark.cu']),
        ('massless_cl16_positive_control_v1', 'massless_cl16', [],
         ['cuda/massless_cl16_positive_control.cu']),
        ('physical_null_graviton_arrow_v1', 'physical_null_arrow', [str(basis)],
         ['cuda/physical_null_graviton_arrow.cu']),
    ]
    for name, binary_name, arguments, sources in suites:
        out = root / 'results' / name
        binary = out / binary_name
        started = time.monotonic()
        values = []
        for mode in ('device_report', 'replay_report'):
            result = out / f'{mode}.json'
            with (out / f'{mode}.log').open('w') as log:
                subprocess.run([str(binary), *arguments, str(result)], cwd=root,
                               stdout=log, stderr=subprocess.STDOUT, check=True)
            values.append(json.loads(result.read_text()))
        if not values[0]['passed'] or values[0] != values[1]:
            raise ValueError('Exact benchmark replay mismatch')
        artifacts = [out / f'{mode}.json' for mode in ('device_report', 'replay_report')]
        if (out / 'device_report.json.bin').exists():
            payloads = [out / f'{mode}.json.bin' for mode in ('device_report', 'replay_report')]
            if sha(payloads[0]) != sha(payloads[1]):
                raise ValueError('Exact payload replay mismatch')
            artifacts.extend(payloads)
        report = {
            'schema': name.replace('_v1', '-run-v1'), 'passed': True,
            'wall_seconds_two_runs': time.monotonic() - started,
            'binary_sha256': sha(binary), 'runner_sha256': sha(Path(__file__)),
            'sources': [{'path': s, 'sha256': sha(root / s)} for s in sources],
            'physical_join_report_sha256': sha(join_path),
            'physical_basis_sha256': sha(basis) if arguments else None,
            'artifacts': [{'path': str(path.relative_to(root)), 'sha256': sha(path)}
                          for path in artifacts],
            'reference': {'url': 'https://arxiv.org/pdf/2101.05524',
                          'scope': 'Flat limits of scalar projectors (3.13)-(3.16) and supergravity prepotential/Weyl relations (3.17)-(3.18). Normalizations in the implementation are explicitly rephased and unnormalized.'},
            'full_11D_irreducibility_proven': False,
        }
        if name == 'massless_cl16_positive_control_v1':
            report['reference'] = {
                'url': 'https://arxiv.org/abs/1206.1255',
                'scope': 'Spin(16) to Spin(9) massless-multiplet branching. The local certificate proves its explicit Cl16 module is irreducible and checks Cartan characters, not the physical component-basis join.',
            }
        if name == 'physical_null_graviton_arrow_v1':
            dependencies = [out / 'source_snapshot' / f'{stem}.json' for stem in (
                'adynkra_11d_physical_component_k', 'adynkra_11d_graviton_gravitino_relative')]
            for dependency in dependencies:
                if not json.loads(dependency.read_text())['passed']:
                    raise ValueError('Historical component receipt failed')
            component, relative = [json.loads(path.read_text()) for path in dependencies]
            expected_relative = next(binding['expected_sha256'] for binding in component['dependency_bindings']
                                     if binding['path'].endswith('adynkra_11d_graviton_gravitino_relative.json'))
            if sha(dependencies[1]) != expected_relative:
                raise ValueError('Historical component/relative binding mismatch')
            majorana_hash = next(record['sha256'] for record in join['historical_sources']
                                 if record['path'].endswith('eleven_dimensional_majorana.rs'))
            if relative['source_sha256']['src/eleven_dimensional_majorana.rs'] != majorana_hash:
                raise ValueError('Physical arrow/Majorana convention mismatch')
            report['historical_sources'] = [
                {'path': str(path.relative_to(root)), 'sha256': sha(path)} for path in dependencies]
            report['reference'] = {
                'url': 'https://arxiv.org/abs/hep-th/0101037',
                'scope': 'Metric transformation inferred in the pinned relative-normalization report from equation (41). Historical Euler/gauge dimensions are bound, not freshly replayed here.',
            }
        tmp = out / 'report.json.tmp'
        tmp.write_text(json.dumps(report, indent=2) + '\n')
        tmp.replace(out / 'report.json')
        print(json.dumps({'suite': name, 'passed': True, 'wall_seconds_two_runs': report['wall_seconds_two_runs']}))


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('root', type=Path)
    run(p.parse_args().root)
