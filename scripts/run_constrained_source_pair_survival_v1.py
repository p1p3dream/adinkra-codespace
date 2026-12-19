#!/usr/bin/env python3
"""Validate bounded restrictions to the actual two-constraint scalar sources."""
import fcntl
import hashlib
import json
from pathlib import Path
import subprocess
import time
root = Path(__file__).resolve().parent.parent
out = root / 'results/constrained_source_pair_survival_v1'
out.mkdir(exist_ok=True)
binary = out / 'probe'
source = root / 'cuda/constrained_source_pair_survival_v1.cu'
def sha(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()
def write(p, value):
    tmp = p.with_suffix(p.suffix + '.tmp')
    tmp.write_text(json.dumps(value, indent=2) + '\n')
    tmp.replace(p)
paths = [source, binary, Path(__file__).resolve()]
inputs = [root / x for x in (
    'results/scalar_polynomial_graviton_descendants_v1/device.json.bin',
    'results/constrained_source_descendant560_v1/normal.json.bin',
    'results/constrained_scalar_hook31000_anchor_v1/normal.json.bin')]
priors = {
    'constrained_source_survival_v1': '7ac894e5b7f4eec807cb6afe291809ee20e95c9349335c2321f29cb9b8785eb5',
    'smaller_global_graviton_lift_v1': '78ad2b3503684571722086b1af5695d26a35f21a44146380450b113393389f4e',
    'smaller_graviton_two_constraints_v1': 'ad555d0c2c5cd212ac8d52f57ad95a82abb58ab30bedf33982aa77b575d67b78',
    'constrained_source_descendant560_v1': '42ed2fd3ac1c3206fa257adec1837b874f98aab3297aac6996e3f8c75adadfcb',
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
for p in inputs:
    if sha(p)!=parent_artifacts[str(p.relative_to(root))]: raise ValueError('Direct input mismatch')
paths.extend(inputs)
for name in (
    'docs/adynkra-11d-smaller-global-graviton-lift-proof-20260913.md',
    'docs/adynkra-11d-smaller-graviton-two-constraint-proof-20260913.md',
    'docs/adynkra-11d-filtered-scalar-degree30-global-graviton-lift-proof-20260913.md',
    'docs/adynkra-11d-exterior-clifford-regular-bridge-proof-20260913.md',
    'cuda/primitive_scalar_exterior_clifford_bridge.cu',
    'cuda/scalar_polynomial_graviton_descendants.cu',
    'cuda/constrained_source_descendant560_v1.cu',
    'docs/constrained-construction-source-descendant560-contract-20260913.md',
    'docs/constrained-construction-source-descendant560-proof-20260913.md'):
    p=root/name
    if sha(p)!=parent_artifacts[name]: raise ValueError('Prior proof/producer mismatch: '+name)
    paths.append(p)
paths.append(root/'docs/constrained-construction-source-pair-survival-contract-20260913.md')
paths += [root/'docs/adynkra-11d-scalar-quartic-graviton-lift-obstruction-20260913.md',root/'cuda/scalar_quartic_primitive_graviton_gate.cu',root/'results/scalar_quartic_primitive_graviton_gate_v1/validation_report.json']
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
    if not result['passed'] or any(result[k] for k in ('bad','pair_bad','gather_bad','control_bad','primitive_bad')) or any(result[k] for k in ('h10_included','physical_gauge_descent_proved','susy_join_verified','irreducibility_proved')) or not result['both_sign_branches'] or not result['both_560_pieces_retained'] or result['momentum_physical_axis'] != 10:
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
write(out / 'validation_report.json', {'passed': True, 'stages': stages, 'source_and_binary_hashes': bindings, 'parent_seals': priors, 'constrained_source_560_witness': baseline[0]['constrained_source_560_witness'], 'constrained_source_45_witness': baseline[0]['constrained_source_45_witness'], 'susy_join_verified': False, 'irreducibility_proved': False})
