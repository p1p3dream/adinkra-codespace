#!/usr/bin/env python3
"""Freeze a historical component reference and map the two research tracks.

This performs provenance checks only, not a replay of mathematical identities.
"""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess


def digest(data):
    return hashlib.sha256(data).hexdigest()


def main(root, history):
    root, history = root.resolve(), history.resolve()
    out = root / 'results/two_track_evidence_v2'
    if out.exists():
        raise ValueError('Refusing to overwrite a prior evidence map')
    report_path = history / 'results/adynkra_11d_physical_component_k.json'
    report_bytes = report_path.read_bytes()
    report = json.loads(report_bytes)
    if not report['passed']:
        raise ValueError('Historical component report failed')
    commit = subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=history, text=True).strip()
    frozen = {'report.json': report_bytes}
    sources, dependencies = [], []
    for name, expected in report['source_sha256'].items():
        data = subprocess.check_output(['git', 'show', f'{commit}:{name}'], cwd=history)
        if digest(data) != expected:
            raise ValueError(f'Historical source does not match receipt: {name}')
        frozen[f'sources/{Path(name).name}'] = data
        working = history / name
        sources.append({'path': name, 'sha256': expected, 'commit': commit,
                        'working_copy_matches': working.exists() and digest(working.read_bytes()) == expected})
    for entry in report['dependency_bindings']:
        data = (history / entry['path']).read_bytes()
        if digest(data) != entry['expected_sha256'] or not json.loads(data)['passed']:
            raise ValueError(f'Historical dependency differs: {entry["path"]}')
        frozen[f'dependencies/{Path(entry["path"]).name}'] = data
        dependencies.append({'path': entry['path'], 'sha256': digest(data)})
    index = root / 'results/supersymmetry_volume_projector_v1/session_certificate_index.json'
    index_bytes = index.read_bytes()
    checkpoint = json.loads(index_bytes)
    if not checkpoint['passed'] or checkpoint['full_11D_off_shell_irreducibility_proven']:
        raise ValueError('Invalid scoped checkpoint')
    frozen['input_certificate_index.json'] = index_bytes
    fourd = []
    for name in ('adynkra_4d_n1_adynkrafield_operator_validation',
                 'adynkra_4d_n1_minimal_action_validation',
                 'adynkra_4d_n1_minimal_curvature_complex_validation'):
        path = root / 'results' / f'{name}.json'
        data = path.read_bytes()
        value = json.loads(data)
        if not value['passed']:
            raise ValueError(f'Historical 4D reference failed: {name}')
        frozen[f'fourd/{name}.json'] = data
        fourd.append({'path': str(path.relative_to(root)), 'sha256': digest(data),
                      'historical_report_passed': True, 'fresh_replay_performed': False,
                      'source_hash_binding_present': bool(value.get('source_sha256'))})
    out.mkdir()
    for name, data in frozen.items():
        path = out / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
    value = {
        'schema': 'two-track-evidence-map-v1',
        'reference_provenance_passed': True,
        'new_mathematical_certificate': False,
        'coefficient_arithmetic_performed': False,
        'historical_component_report': {'path': str(report_path), 'sha256': digest(report_bytes)},
        'source_bindings': sources, 'dependency_bindings': dependencies,
        'four_dimensional_references': fourd,
        'input_audited_suites': len(checkpoint['suites']),
        'input_index_sha256': digest(index_bytes),
        'snapshots': [{'path': name, 'sha256': digest(data)} for name, data in sorted(frozen.items())],
        'tracks': {
            'A_prepotential': {
                'status': 'category_and_candidate_selection',
                'do_not_repeat': ['Polynomial-local raw scalar projector search',
                                 'Strict parent search into unchanged physical target'],
                'next_gate': 'Specify one unexcluded constrained/gauge or enlarged-target construction before building operators.',
                'off_shell_completion_constructed': False,
            },
            'B_equations': {
                'status': 'historical_component_reference_recovered',
                'existing': 'Component K, curvature F, Euler and Noether identities; not a superfield equation.',
                'next_gate': 'Join an equation-bearing source before imposing Euler equations to the component gauge/field/equation complex.',
                'four_dimensional_existing': 'Separate historical Rust reports include the old-minimal compensator action and 72-dimensional adynkrafield operator.',
                'four_dimensional_gap': 'Bind/replay historical sources; global polynomial equivalence of the adynkrafield coordinate map is not certified by its seven sampled fibers.',
                'nonlinear_deformation_started': False,
            },
        },
        'boundary': 'A reference inventory and provenance snapshot only. No new equation, prepotential, irreducibility proof or GPU replay.',
    }
    (out / 'evidence_map.json').write_text(json.dumps(value, indent=2) + '\n')
    print(json.dumps({'reference_provenance_passed': True, 'input_audited_suites': len(checkpoint['suites']),
                      'historical_sources_recovered': len(sources), 'dependencies_verified': len(dependencies)}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('root', type=Path)
    parser.add_argument('history', type=Path)
    args = parser.parse_args()
    main(args.root, args.history)
