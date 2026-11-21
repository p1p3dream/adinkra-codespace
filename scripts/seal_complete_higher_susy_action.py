#!/usr/bin/env python3
"""Join completed full-size validations and the finite closure proof."""
import argparse
import fcntl
import hashlib
import json
from pathlib import Path
import shutil
import subprocess


MODES = ('memcheck', 'synccheck', 'device', 'replay')


def main(root):
    root = root.resolve()
    out = root / 'results/complete_higher_susy_action_v1'
    out.mkdir(exist_ok=True)
    if (out / 'report.json').exists():
        raise ValueError('Refusing to overwrite a completed seal')
    proof = root / 'docs/adynkra-11d-complete-curved-resolution-proof-20260912.md'
    if 'Status: validated' not in proof.read_text():
        raise ValueError('Proof promotion requires review of the finished validation receipts')
    cache = {}
    artifacts = set()

    def sha(path):
        path = Path(path)
        st = path.stat()
        key = (st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns)
        if key not in cache:
            with path.open('rb') as stream:
                cache[key] = hashlib.file_digest(stream, 'sha256').hexdigest()
        return cache[key]

    def record(path):
        path = Path(path)
        return {'path': str(path.relative_to(root)), 'sha256': sha(path)}

    def check(path, expected):
        if sha(path) != expected:
            raise ValueError(f'Artifact drift: {path}')
        artifacts.add(path)

    def write(path, value):
        path.write_text(json.dumps(value, indent=2) + '\n')

    index_path = root / 'results/supersymmetry_volume_projector_v1/session_certificate_index.json'
    index = json.loads(index_path.read_text())
    if not index['passed'] or len(index['suites']) != 83 or index['full_11D_off_shell_irreducibility_proven']:
        raise ValueError('Expected the scoped 83-suite input checkpoint')
    snapshot = out / 'input_certificate_index.json'
    if snapshot.exists() and snapshot.read_bytes() != index_path.read_bytes():
        raise ValueError('Input checkpoint drift')
    snapshot.write_bytes(index_path.read_bytes())
    artifacts.add(snapshot)
    for suite in index['suites']:
        directory = root / 'results' / suite['suite']
        for name, key in (('report.json', 'report_sha256'), ('retrieval_audit.json', 'audit_sha256')):
            path = directory / name
            check(path, suite[key])
            if not json.loads(path.read_text())['passed']:
                raise ValueError('Failed input receipt')
    for entry in index['proofs']:
        check(root / entry['path'], entry['sha256'])

    manifests = {mode: [] for mode in MODES}
    logs = {mode: [] for mode in MODES}
    validations = {}
    families = (
        ('cubic_WF', 'weyl_fermion_cubic_validation_v1', (3025, 9075, 18150, 25410, 25410, 18150, 9075, 3025, 605)),
        ('quartic_WG', 'weyl_fourform_quartic_validation_v1', (3025, 9075, 18150, 25410, 25410, 18150)),
    )
    for family, directory, counts in families:
        folder = root / 'results' / directory
        validation_path = folder / 'validation_report.json'
        validation = json.loads(validation_path.read_text())
        if not all(validation.get(k) for k in ('passed', 'full_size_memcheck_and_synccheck', 'all_four_mode_payloads_identical')):
            raise ValueError(f'Incomplete validation: {family}')
        if validation['input_checkpoint_sha256'] != sha(snapshot):
            raise ValueError('Validation used a different checkpoint')
        check(folder / 'input_certificate_index.json', sha(snapshot))
        artifacts.add(validation_path)
        for path, digest in validation['source_and_binary_hashes'].items():
            check(root / path, digest)
        entries = {(e['mode'], e['level']): e for e in validation['stages']}
        if len(entries) != len(MODES) * len(counts) or len(entries) != len(validation['stages']):
            raise ValueError('Missing or duplicated stage receipt')
        reference = {}
        for mode in MODES:
            for level, count in enumerate(counts):
                entry = entries[(mode, level)]
                if entry['source_columns'] != count:
                    raise ValueError('Incomplete source coverage')
                report = folder / f'{mode}_level{level}.json'
                payload = Path(str(report) + '.bin')
                log = folder / f'{mode}_level{level}.log'
                for path, key in ((report, 'report_sha256'), (payload, 'payload_sha256'), (log, 'log_sha256')):
                    check(path, entry[key])
                value = json.loads(report.read_text())
                if not value['passed']:
                    raise ValueError('Failed stage')
                if mode == 'memcheck':
                    reference[level] = (value, sha(payload))
                elif reference[level] != (value, sha(payload)):
                    raise ValueError('Stage replay mismatch')
                text = log.read_text()
                if mode in ('memcheck', 'synccheck') and 'ERROR SUMMARY: 0 errors' not in text:
                    raise ValueError('Missing full sanitizer receipt')
                logs[mode].append(f'### {family} level {level}\n{text}')
                manifests[mode].append({'family': family, 'level': level,
                                        'source_columns': count, 'bytes': payload.stat().st_size,
                                        'sha256': sha(payload)})
        validations[family] = validation

    # A4 consumed ordinary cubic files. Equal chunk layouts use whole-file
    # hashes; the differently chunked level1 map is compared rationally on GPU.
    joins = []
    names = ['weyl_fermion_cubic_bottom_stream_v1/optimized_report.json.bin',
             'weyl_fermion_cubic_level1_probe_v1/full_report.json.bin',
             *(f'weyl_fermion_cubic_tail_probe_v1/level{i}_full.json.bin' for i in range(2, 6))]
    for level, name in enumerate(names):
        original = root / 'results' / name
        validated = root / f'results/weyl_fermion_cubic_validation_v1/memcheck_level{level}.json.bin'
        if level == 1:
            artifacts.update((original, validated))
            continue
        left = sha(original)
        right = sha(validated)
        if left != right:
            raise ValueError(f'Quartic input differs from validated cubic map: {level}')
        artifacts.update((original, validated))
        joins.append({'level': level, 'sha256': left,
                      'comparison': 'whole-file SHA256'})

    # Re-run the small auxiliary checks under this persistent, hashed launcher.
    auxiliary = (
        ('cubic_level1_join', root / 'results/cubic_level1_rational_join_v1/probe',
         lambda output: [str(root / 'results/weyl_fermion_cubic_level1_probe_v1/full_report.json.bin'),
                         str(root / 'results/weyl_fermion_cubic_validation_v1/memcheck_level1.json.bin'), str(output)], True),
        ('weights', root / 'results/quartic_charge_products_probe_v1/probe',
         lambda output: [str(root), str(output)], True),
        ('deduction', root / 'results/physical_curved_closure_deduction_v1/probe',
         lambda output: [str(root / 'results/physical_susy_arity_bound_v1/device_report.json.bin'), str(output)], True),
        ('raw_spinor', root / 'results/weyl_fourform_quartic_raw_check_v1/probe',
         lambda output: [str(root), str(output), '8'], False),
    )
    with (root / 'results/scalar_source_certificate_queue/queue.lock').open('w') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        for family, binary, arguments, has_payload in auxiliary:
            artifacts.add(binary)
            baseline = None
            for mode in MODES:
                report = out / f'{family}_{mode}.json'
                log = out / f'{family}_{mode}.log'
                command = [str(binary), *arguments(report)]
                if mode in ('memcheck', 'synccheck'):
                    command = ['/usr/local/cuda/bin/compute-sanitizer', '--tool', mode,
                               '--error-exitcode', '99', *command]
                with log.open('w') as stream:
                    subprocess.run(command, cwd=root, check=True, stdout=stream, stderr=subprocess.STDOUT)
                value = json.loads(report.read_text())
                if not value['passed']:
                    raise ValueError('Auxiliary check failed')
                if family == 'cubic_level1_join' and (value['coefficient_comparisons'] != 784025550 or value['wrong_numerator_controls'] != 784025550):
                    raise ValueError('Incomplete rational coefficient join')
                if family == 'raw_spinor' and (value['checks'] != 181984 or value['wrong_product_sign_controls'] <= 0):
                    raise ValueError('Incomplete raw spinor control')
                text = log.read_text()
                if mode in ('memcheck', 'synccheck') and 'ERROR SUMMARY: 0 errors' not in text:
                    raise ValueError('Auxiliary sanitizer failure')
                payload = Path(str(report) + '.bin') if has_payload else report
                if family == 'weights':
                    original = root / 'results/quartic_charge_products_probe_v1/report.json.bin'
                    if sha(payload) != sha(original):
                        raise ValueError('Quartic weights differ from the table used by the map construction')
                    artifacts.add(original)
                current = (value, sha(payload))
                if baseline is None:
                    baseline = current
                elif current != baseline:
                    raise ValueError('Auxiliary replay mismatch')
                artifacts.update((report, payload, log))
                logs[mode].append(f'### {family}\n{text}')
                manifests[mode].append({'family': family, 'bytes': payload.stat().st_size, 'sha256': sha(payload)})
    joins.append({'level': 1, 'comparison': 'Full GPU rational coefficient equality', 'coefficient_comparisons': 784025550})
    if any(manifests[mode] != manifests['device'] for mode in MODES):
        raise ValueError('Combined content index mismatch')

    dependencies = set()
    def visit(path):
        if path in dependencies:
            return
        dependencies.add(path)
        for line in path.read_text().splitlines():
            if line.startswith('#include "'):
                visit(path.parent / line.split('"')[1])
    for name in ('weyl_fermion_cubic_bottom_stream.cu', 'weyl_fermion_cubic_tensor_probe.cu',
                 'weyl_fourform_quartic_bottom_stream.cu', 'weyl_fourform_quartic_tail_probe.cu',
                 'weyl_fourform_quartic_terminal_probe.cu', 'quartic_charge_products_probe.cu',
                 'physical_curved_closure_deduction.cu', 'weyl_fourform_quartic_raw_check.cu',
                 'cubic_level1_rational_join.cu'):
        visit(root / 'cuda' / name)
    artifacts.update(dependencies)
    artifacts.add(proof)
    value = {'schema': 'complete-higher-susy-action-v1', 'passed': True,
             'full_size_memcheck_and_synccheck': True, 'full_A3_exported': True,
             'full_A4_exported': True, 'full_higher_susy_action_exported': True,
             'constant_residuals_algebraically_deduced': True,
             'quintic_sextic_arrays_materialized': False,
             'full_11D_off_shell_irreducibility_proven': False,
             'content_index': manifests['device']}
    encoded = b'HIGHACT1' + json.dumps(manifests['device'], sort_keys=True, separators=(',', ':')).encode() + b'\n'
    for mode in MODES:
        report = out / f'{mode}_report.json'
        payload = Path(str(report) + '.bin')
        log = out / (f'{mode}.log' if mode in ('memcheck', 'synccheck') else f'{mode}_report.log')
        write(report, value)
        payload.write_bytes(encoded)
        log.write_text('\n'.join(logs[mode]))
        artifacts.update((report, payload, log))
    binary = out / 'higher_action'
    shutil.copy2(root / 'results/physical_curved_closure_deduction_v1/probe', binary)
    report = {
        **value, 'schema': 'complete-higher-susy-action-run-v1',
        'input_audited_suites': 83, 'cubic_input_identity_joins': joins,
        'binary_sha256': sha(binary),
        'primary_binary_role': 'Finite deduction checker; coefficient executables are individually bound in artifacts.',
        'payload_format': 'Content-addressed index. All actual coefficient payloads are separately included in artifacts.',
        'sources': [record(proof)], 'artifacts': [record(p) for p in sorted(artifacts)],
        'runner_path': str(Path(__file__).resolve().relative_to(root)),
        'runner_sha256': sha(Path(__file__).resolve()),
        'boundary': 'Complete curved polynomial action on the fixed on-shell resolution. No off-shell auxiliary completion or unrestricted irreducibility theorem.',
    }
    write(out / 'report.json', report)
    print(json.dumps({'passed': True, 'full_higher_susy_action_exported': True,
                      'full_11D_off_shell_irreducibility_proven': False}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('root', type=Path)
    main(parser.parse_args().root)
