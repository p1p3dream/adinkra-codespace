#!/usr/bin/env python3
"""Source-bound curvature/Euler comparison and full polynomial E K test."""
import fcntl
import hashlib
import json
from pathlib import Path
import subprocess
import time


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


root = Path(__file__).resolve().parent.parent
out = root / 'results/component_euler_reference_join_v1'
source = root / 'cuda/component_euler_reference_join.cu'
binary = out / 'probe'
euler_input = root / 'results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin'
gauge_input = root / 'results/component_susy_euler_polynomial_v1/device.json.bin'
paths = [source, binary, Path(__file__).resolve(), euler_input, gauge_input, root / 'results/component_susy_euler_polynomial_v1/validation_report.json']
binding = json.loads((out / 'reference_bindings.json').read_text())
paths.append(out / 'reference_bindings.json')
for entry in binding['sources']:
    path = out / entry['snapshot']
    if sha(path) != entry['sha256']: raise ValueError('Historical source drift')
    paths.append(path)
seen = set()
def visit(p):
    if p in seen: return
    seen.add(p)
    if p not in paths: paths.append(p)
    for line in p.read_text().splitlines():
        if line.startswith('#include \"'):
            visit(p.parent / line.split('\"')[1])
visit(source)
hashes = {str(p.relative_to(root)): sha(p) for p in paths}
baseline = None
stages = []
with (root / 'results/scalar_source_certificate_queue/queue.lock').open('w') as lock:
    fcntl.flock(lock, fcntl.LOCK_EX)
    for mode in ('memcheck', 'synccheck', 'device', 'replay'):
        report, log = out / f'{mode}.json', out / f'{mode}.log'
        if report.exists() or log.exists():
            raise ValueError('Refusing to overwrite a prior stage')
        command = [str(binary), str(euler_input), str(gauge_input), str(report)]
        if mode in ('memcheck', 'synccheck'):
            command = ['/usr/local/cuda/bin/compute-sanitizer', '--tool', mode,
                       '--error-exitcode', '99', *command]
        start = time.monotonic()
        with log.open('w') as stream:
            subprocess.run(command, check=True, cwd=root, stdout=stream, stderr=subprocess.STDOUT)
        value = json.loads(report.read_text())
        if not value['passed'] or value['reference_coefficient_checks'] != 4884770 or value['gauge_coefficient_checks'] != 5103780:
            raise ValueError('Incomplete reference or gauge coefficient check')
        if mode in ('memcheck', 'synccheck') and 'ERROR SUMMARY: 0 errors' not in log.read_text():
            raise ValueError('Missing sanitizer receipt')
        current = (value, sha(Path(str(report) + '.bin')))
        if baseline is None:
            baseline = current
        elif current != baseline:
            raise ValueError('Replay mismatch')
        stages.append({'mode': mode, 'wall_seconds': time.monotonic() - start,
                       'report_sha256': sha(report), 'log_sha256': sha(log),
                       'payload_sha256': current[1]})
        print(json.dumps(stages[-1]), flush=True)
if hashes != {str(p.relative_to(root)): sha(p) for p in paths}:
    raise ValueError('Source or binary drift')
(out / 'validation_report.json').write_text(json.dumps({
    'passed': True, 'prototype_only': True, 'new_suite_sealed': False,
    'source_and_binary_hashes': hashes, 'stages': stages,
    'boundary': 'Coefficientwise comparison to the translated source-bound historical curvature/Euler formulas and E K identity. Not a historical binary replay, full ghost complex, off-shell closure or prepotential construction.',
}, indent=2) + '\n')
