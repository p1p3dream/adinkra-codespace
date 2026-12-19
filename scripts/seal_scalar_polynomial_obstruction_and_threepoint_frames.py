#!/usr/bin/env python3
"""Bind the complete scalar polynomial obstruction and physical cubic frames."""
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
records = {}
cache = {}

def bind(path, expected=None):
    st = path.stat()
    key = (st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns)
    if key not in cache:
        with path.open('rb') as stream:
            digest = hashlib.file_digest(stream, 'sha256').hexdigest()
        after = path.stat()
        if key != (after.st_dev, after.st_ino, after.st_size, after.st_mtime_ns, after.st_ctime_ns):
            raise ValueError('Changed during hashing: ' + str(path))
        cache[key] = digest
    digest = cache[key]
    if expected is not None and digest != expected:
        raise ValueError('Input hash mismatch: ' + str(path))
    name = str(path.relative_to(ROOT))
    if name in records and records[name] != digest:
        raise ValueError('Conflicting binding')
    records[name] = digest
    return digest

prior_path = ROOT / 'results/vector_gamma_constraint_graviton_gate_v2/sealed_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('scalar_polynomial_graviton_descendants_v1', 'threepoint_physical_frame_preflight_v1'):
    folder = ROOT / 'results' / family
    report = folder / 'validation_report.json'
    value = json.loads(report.read_text())
    if not value['passed'] or [s['mode'] for s in value['stages']] != ['memcheck', 'synccheck', 'device', 'replay']:
        raise ValueError('Missing validation')
    bind(report)
    for name, digest in value['source_and_binary_hashes'].items():
        bind(ROOT / name, digest)
    for stage in value['stages']:
        for ext, key in (('.json', 'report_sha256'), ('.log', 'log_sha256'), ('.json.bin', 'payload_sha256')):
            bind(folder / (stage['mode'] + ext), stage[key])
for name in ('adynkra-11d-scalar-polynomial-full-graviton-contract-20260913.md', 'adynkra-11d-scalar-polynomial-full-graviton-proof-20260913.md', 'adynkra-11d-threepoint-physical-frame-proof-20260913.md'):
    bind(ROOT / 'docs' / name)
bind(Path(__file__).resolve())
support = json.loads((ROOT / 'results/scalar_polynomial_graviton_descendants_v1/device.json').read_text())
frame = json.loads((ROOT / 'results/threepoint_physical_frame_preflight_v1/device.json').read_text())
if not support['all_seventeen_roots_present'] or support['bad'] or support['gather_bad'] or frame['bad']:
    raise ValueError('Incomplete finite witness')
value = {
    'passed': True,
    'schema': 'scalar-polynomial-obstruction-and-threepoint-frames-v1',
    'receipt_kind': 'Artifact binding for exact GPU witnesses and written proofs, not an automated formal proof checker',
    'new_gpu_validation_stages': 8,
    'all_seventeen_graviton_q_roots_present': True,
    'scalar_q_p_squared_polynomial_algebra_closed_under_undressed_graviton_criterion': True,
    'all_lorentz_scalar_constraint_operators_excluded': False,
    'threepoint_physical_dimensions': [84, 84, 128],
    'complex_noncollinear_null_kinematics_verified': True,
    'cubic_ward_identity_verified': False,
    'fermionic_cubic_completion_verified': False,
    'irreducibility_proved': False,
    'artifacts': dict(sorted(records.items())),
}
output = ROOT / 'results/scalar_polynomial_obstruction_and_threepoint_frames_v1/report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('SCALAR_POLYNOMIAL_AND_THREEPOINT_FRAMES_SEALED', bind(output), 'artifacts', len(value['artifacts']))
