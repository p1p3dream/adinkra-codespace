#!/usr/bin/env python3
"""Validate the primitive P13 split and one actual-source invariant pairing."""
import fcntl
import hashlib
import json
from pathlib import Path
import subprocess
import time
root = Path(__file__).resolve().parent.parent
out = root / 'results/constrained_source_1408_p13_v1'
out.mkdir(exist_ok=True)
binary = out / 'probe'
source = root / 'cuda/constrained_source_1408_p13_v1.cu'
def sha(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()
def write(p, value):
    tmp = p.with_suffix(p.suffix + '.tmp')
    tmp.write_text(json.dumps(value, indent=2) + '\n')
    tmp.replace(p)
paths = [source, binary, Path(__file__).resolve()]
inputs = [root / x for x in (
    'data/eleven_dimensional_bridge/level13_01001_highest_weight_kernel_1.i16le',
    'data/eleven_dimensional_bridge/level13_01001_highest_weight_kernel_2.i16le',
    'results/constrained_scalar_spinor1408_lift_v1/normal.json.bin',
    'results/scalar_polynomial_graviton_descendants_v1/device.json.bin')]
priors = {
    'constrained_source_pair_survival_v1': '87011633963c93a253b620e7680a3e2842a503638b6c4a035f994cf7c0be15cf',
    'constrained_scalar_spinor1408_lift_v1': 'fc9063166e456bc3c12bc1adcc622f0d124ac505fba188b58aecac593a01f0a0',
}
parent_artifacts = {}
for family, expected in priors.items():
    p=root/'results'/family/'sealed_report.json'
    if sha(p)!=expected: raise ValueError('Frozen parent seal mismatch')
    value=json.loads(p.read_text())
    if not value['passed']: raise ValueError('Failed parent')
    paths.append(p)
    for name,digest in value['artifacts'].items():
        if name in parent_artifacts and parent_artifacts[name]!=digest: raise ValueError('Parent conflict')
        parent_artifacts[name]=digest
frozen = root/'results/constrained_source_1408_next_gate/frozen_inputs.json'
paths.append(frozen)
for name,digest in json.loads(frozen.read_text())['artifacts'].items():
    p=root/name
    if sha(p)!=digest: raise ValueError('Frozen input mismatch: '+name)
    paths.append(p)
for p in inputs:
    name=str(p.relative_to(root))
    if name in parent_artifacts and sha(p)!=parent_artifacts[name]: raise ValueError('Direct input mismatch')
paths.extend(inputs)
for name in (
    'docs/constrained-construction-source-pair-survival-contract-20260913.md',
    'docs/constrained-construction-source-pair-survival-proof-20260913.md'):
    p=root/name
    if sha(p)!=parent_artifacts[name]: raise ValueError('Prior proof mismatch: '+name)
    paths.append(p)
paths.append(root/'docs/constrained-construction-source-1408-p13-contract-20260913.md')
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
    if not result['passed'] or any(result[k] for k in ('bad','lambda_bad','highest_bad','gather_bad','pair_bad','control_bad')) or any(result[k] for k in ('physical1408_normalization_joined','equals_existing560_row_on_source','gauge_quotient_constructed','irreducibility_proved')) or result['mask_checks'] != 226652:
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
write(out / 'validation_report.json', {'passed': True, 'stages': stages, 'source_and_binary_hashes': bindings, 'parent_seals': priors, 'primitive1408_source_survives_on_fixed_witness': baseline[0]['primitive1408_source_survives_on_fixed_witness'], 'physical1408_normalization_joined': False, 'gauge_quotient_constructed': False, 'irreducibility_proved': False})
