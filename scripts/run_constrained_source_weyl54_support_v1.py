#!/usr/bin/env python3
"""Validate the primitive P13 split and one actual-source invariant pairing."""
import fcntl
import hashlib
import json
from pathlib import Path
import subprocess
import time
root = Path(__file__).resolve().parent.parent
out = root / 'results/constrained_source_weyl54_support_v1'
out.mkdir(exist_ok=True)
binary = out / 'probe'
source = root / 'cuda/constrained_source_weyl54_support_v1.cu'
def sha(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()
def write(p, value):
    tmp = p.with_suffix(p.suffix + '.tmp')
    tmp.write_text(json.dumps(value, indent=2) + '\n')
    tmp.replace(p)
paths = [source, binary, Path(__file__).resolve()]
inputs = [root / x for x in (
    'results/graviton_repair_ray_pbw_v2/device.json.bin',
    'results/scalar_polynomial_graviton_descendants_v1/device.json.bin')]
priors = {
    'direct_scalar_generic_simplicity_obstruction_v1': '7a60a9239c901580ad179bff0c88ed1d24d58fc92cad1a63a9d1e4ffe6a703c8',
    'smaller_graviton_two_constraints_v1': 'ad555d0c2c5cd212ac8d52f57ad95a82abb58ab30bedf33982aa77b575d67b78',
    'constrained_construction_graviton_dual_norm_v1': '695ba6f9dabb7ca78dddc5161529b17ee689336f1e320d82a318449641719dc8',
}
def artifacts(value):
    a=value['artifacts']
    if isinstance(a,dict): return a
    return {r['path']:r['sha256'] for r in value.get('inputs',[])+a}
parent_artifacts = {}
for family, expected in priors.items():
    p=root/'results'/family/'sealed_report.json'
    if sha(p)!=expected: raise ValueError('Frozen parent seal mismatch')
    value=json.loads(p.read_text())
    if not value['passed']: raise ValueError('Failed parent')
    paths.append(p)
    for name,digest in artifacts(value).items():
        if name in parent_artifacts and parent_artifacts[name]!=digest: raise ValueError('Parent conflict')
        parent_artifacts[name]=digest
for p in inputs:
    name=str(p.relative_to(root))
    if name in parent_artifacts and sha(p)!=parent_artifacts[name]: raise ValueError('Direct input mismatch')
paths.extend(inputs)
for name in (
    'results/primitive_scalar_graviton_raw_image_v1/device.json.bin',
    'results/graviton_repair_ray_pbw_v2/validation_report.json',
    'results/primitive_scalar_graviton_raw_image_v1/validation_report.json',
    'results/fock_little_group_scalar_spectrum_v2/device.json',
    'results/fock_little_group_scalar_spectrum_v2/device.json.bin',
    'docs/adynkra-11d-exterior-clifford-regular-bridge-proof-20260913.md',
    'docs/adynkra-11d-smaller-graviton-two-constraint-proof-20260913.md',
    'docs/adynkra-11d-smaller-global-graviton-lift-proof-20260913.md',
    'docs/constrained-construction-graviton-dual-normalization-frozen-gate-20260913.md',
    'cuda/primitive_scalar_graviton_raw_image.cu',
    'cuda/graviton_repair_ray_pbw_v2.cu'):
    p=root/name
    if sha(p)!=parent_artifacts[name]: raise ValueError('Prior input mismatch: '+name)
    paths.append(p)
paths.append(root/'docs/constrained-construction-weyl54-support-contract-20260913.md')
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
    if not result['passed'] or any(result[k] for k in ('bad','dual_bad','q_bad','weight_bad','pbw_bad','control_bad')) or not result['two_inequivalent_multiplicity_supports'] or any(result[k] for k in ('generic_simple_for_this_extraction','full_generic_quotient_rank_computed','physical_gauge_kernel_established','local_indecomposability_decided','irreducibility_proved')):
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
write(out / 'validation_report.json', {'passed': True, 'stages': stages, 'source_and_binary_hashes': bindings, 'parent_seals': priors, 'two_inequivalent_multiplicity_supports':True, 'generic_simple_for_this_extraction':False, 'physical_gauge_kernel_established':False, 'irreducibility_proved':False})
