#!/usr/bin/env python3
"""Bind the exterior comparison and complete h,A,psi cubic sector."""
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

prior_path = ROOT / 'results/primitive_scalar_kernel_and_gravitino_cubic_v1/report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('primitive_scalar_exterior_clifford_bridge_v1','threepoint_h_a_gravitino_susy_ward_v1'):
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
for note in (
 'adynkra-11d-exterior-clifford-regular-bridge-proof-20260913.md',
 'adynkra-11d-primitive-scalar-graviton-continuation-contract-20260913.md',
 'adynkra-11d-h-a-gravitino-susy-contract-20260913.md',
 'adynkra-11d-h-a-gravitino-susy-proof-20260913.md',
):
    bind(ROOT / 'docs' / note)
bind(Path(__file__).resolve())
ward=json.loads((ROOT/'results/threepoint_h_a_gravitino_susy_ward_v1/device.json').read_text())
if ward['ward_residuals'] or ward['independent_integer_dot_mismatches'] or ward['covariant_RS_action_coefficient']!=[1,1] or ward['complex_rows']!=15138816:
    raise ValueError('Incomplete mixed h,A,psi witness')
value = {
    'passed': True,
    'schema': 'exterior-bridge-and-h-a-gravitino-susy-v1',
    'receipt_kind': 'Artifact binding for exact GPU witnesses and written proof, not an automated formal proof checker',
    'new_gpu_validation_stages': 8,
    'regular_Clifford_comparison_uses_written_tensor_product_proof':True,
    'fixed_ray_graviton_correction_bound':8,
    'graviton_continuation_computed':False,
    'h_A_psi_susy_rows':15138816,
    'covariant_RS_cubic_action_coefficient':'1',
    'all_cubic_susy_sectors_verified':False,
    'local_superfield_reduction_certified':False,
    'irreducibility_proved': False,
    'artifacts': dict(sorted(records.items())),
}
output = ROOT / 'results/exterior_bridge_and_h_a_gravitino_susy_v1/report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('EXTERIOR_BRIDGE_AND_H_A_PSI_SEALED', bind(output), 'artifacts', len(value['artifacts']))
