#!/usr/bin/env python3
"""Polynomial bosonic supersymmetry closure with a complete gauge-lift witness."""
import fcntl
import hashlib
import json
from pathlib import Path
import subprocess
import time


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


root = Path(__file__).resolve().parent.parent
out = root / 'results/component_boson_closure_gauge_homotopy_v1'
source = root / 'cuda/component_boson_closure_gauge_homotopy.cu'
binary = out / 'probe'
euler_input = root / 'results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin'
gauge_input = root / 'results/component_susy_gauge_polynomial_v1/device.json.bin'
paths = [source, binary, Path(__file__).resolve(), euler_input, gauge_input, root / 'results/component_susy_gauge_polynomial_v1/validation_report.json']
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
        if not value['passed'] or value['coefficient_checks'] != 309920688:
            raise ValueError('Incomplete polynomial boson closure check')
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
    'boundary': 'Full bosonic polynomial supersymmetry commutator equals an exported gauge transformation on all 231 bosonic fields. Fermionic Euler homotopy, full-complex closure and off-shell completion are not verified.',
}, indent=2) + '\n')
