#!/usr/bin/env python3
"""Validate the first higher-spin source row descendant."""
import fcntl
import hashlib
import json
from pathlib import Path
import subprocess
import time
root = Path(__file__).resolve().parent.parent
out = root / 'results/constrained_source_descendant560_v1'
out.mkdir(exist_ok=True)
binary = out / 'probe'
source = root / 'cuda/constrained_source_descendant560_v1.cu'
def sha(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()
def write(p, value):
    tmp = p.with_suffix(p.suffix + '.tmp')
    tmp.write_text(json.dumps(value, indent=2) + '\n')
    tmp.replace(p)
paths = [source, binary, Path(__file__).resolve()]
inputs = [root / 'results/constrained_scalar_hook31000_anchor_v1/normal.json.bin', root / 'results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin']
prior_path = root / 'results/constrained_scalar_hook31000_anchor_physical_v1/sealed_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']: raise ValueError('Prior anchor failed')
for p in inputs:
    if sha(p) != prior['artifacts'][str(p.relative_to(root))]: raise ValueError('Prior input mismatch')
basis_path = root / 'results/h_spinor_1760_physical_join_v1/report.json'
basis = json.loads(basis_path.read_text())
if not basis['passed']: raise ValueError('Prior basis failed')
for item in basis['sources'] + basis['historical_sources'] + basis['artifacts']:
    p = root / item['path']
    if sha(p) != item['sha256']: raise ValueError('Pinned basis hash mismatch: '+str(p))
    paths.append(p)
paths.extend(inputs + [prior_path, basis_path])
paths.append(root / 'docs/constrained-construction-source-descendant560-contract-20260913.md')
paths += [root/'docs/adynkra-11d-local-versus-rational-splitting-20260911.md', root/'docs/adynkra-11d-exterior-clifford-regular-bridge-proof-20260913.md', root/'cuda/primitive_scalar_exterior_clifford_bridge.cu']
seen = set()
def visit(p):
    if p in seen:
        return
    seen.add(p)
    paths.append(p)
    for line in p.read_text().splitlines():
        if line.startswith('#include "'):
            visit(p.parent / line.split('"')[1])
visit(source)
bindings = {str(p.relative_to(root)): sha(p) for p in paths}
stages = []
baseline = None
for mode in ('memcheck', 'synccheck', 'normal', 'replay'):
    report, log = out / (mode + '.json'), out / (mode + '.log')
    if report.exists() or log.exists():
        raise ValueError('Refusing to overwrite stage')
    cmd = [str(binary), *map(str, inputs), str(report)]
    if mode in ('memcheck', 'synccheck'):
        cmd = ['/usr/local/cuda/bin/compute-sanitizer', '--tool', mode, '--error-exitcode', '99', *cmd]
    write(out / 'progress.json', {'state': 'waiting_for_gpu_lock', 'mode': mode, 'completed': stages})
    with (root / 'results/scalar_source_certificate_queue/queue.lock').open('w') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        write(out / 'progress.json', {'state': 'running', 'mode': mode, 'completed': stages})
        start = time.monotonic()
        with log.open('w') as stream:
            subprocess.run(cmd, check=True, cwd=root, stdout=stream, stderr=subprocess.STDOUT)
    result = json.loads(report.read_text())
    if not result['passed'] or not result['source_560_detected'] or not result['row_action_transpose'] or result['survival_after_constraints_verified'] or result['physical_rows_completed'] or result['irreducibility_proved'] or result['susy_join_verified'] or any(result[k] for k in ('bad','root_bad','wedge_bad','symmetry_bad','gather_bad','highest_bad')) or result['momentum_physical_axis'] != 10 or result['wedge_factor_re'] != 0 or result['wedge_factor_im'] != 2 or result['dimension'] != 560:
        raise ValueError('Invalid result or scope')
    if mode in ('memcheck', 'synccheck') and 'ERROR SUMMARY: 0 errors' not in log.read_text():
        raise ValueError('Missing sanitizer receipt')
    payload = Path(str(report) + '.bin')
    current = result, sha(payload)
    if baseline is None:
        baseline = current
    elif current != baseline:
        raise ValueError('Replay mismatch')
    stages.append({'mode': mode, 'wall_seconds': time.monotonic()-start, 'report_sha256': sha(report), 'log_sha256': sha(log), 'payload_sha256': current[1], 'result': result})
    write(out / 'progress.json', {'state': 'stage_passed', 'completed': stages})
    print(json.dumps(stages[-1]), flush=True)
if bindings != {str(p.relative_to(root)): sha(p) for p in paths}:
    raise ValueError('Producer changed')
write(out / 'validation_report.json', {'passed': True, 'stages': stages, 'source_and_binary_hashes': bindings, 'source_560_detected': True, 'physical_rows_completed': False, 'survival_after_constraints_verified': False, 'susy_join_verified': False, 'irreducibility_proved': False})
