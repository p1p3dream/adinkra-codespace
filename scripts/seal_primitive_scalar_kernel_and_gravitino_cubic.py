#!/usr/bin/env python3
"""Bind the exact primitive scalar kernel and covariant fermionic cubic benchmark."""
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

prior_path = ROOT / 'results/primitive_scalar_pbw_v2/sealed_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('primitive_scalar_pbw_integer_structure_v1','primitive_scalar_pbw_exact_kernel_v1','threepoint_graviton_gravitino_gauge_ward_v1'):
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
 'adynkra-11d-primitive-scalar-integer-structure-proof-20260913.md',
 'adynkra-11d-primitive-scalar-exact-kernel-proof-20260913.md',
 'adynkra-11d-graviton-gravitino-cubic-contract-20260913.md',
 'adynkra-11d-graviton-gravitino-cubic-gauge-proof-20260913.md',
):
    bind(ROOT / 'docs' / note)
bind(Path(__file__).resolve())
kernel=json.loads((ROOT/'results/primitive_scalar_pbw_exact_kernel_v1/device.json').read_text())
ward=json.loads((ROOT/'results/threepoint_graviton_gravitino_gauge_ward_v1/device.json').read_text())
if not kernel['exact_kernel_certified'] or kernel['integer_kernel_residuals'] or kernel['independent_integer_kernel_vectors']!=42260 or kernel['exact_characteristic_zero_rank']!=23276:
    raise ValueError('Incomplete kernel witness')
if ward['ward_residuals'] or not ward['relative_spin_connection_verified'] or ward['complex_gauge_rows']!=180224:
    raise ValueError('Incomplete covariant gauge witness')
value = {
    'passed': True,
    'schema': 'primitive-scalar-kernel-and-gravitino-cubic-v1',
    'receipt_kind': 'Artifact binding for exact GPU witnesses and written proof, not an automated formal proof checker',
    'new_gpu_validation_stages': 12,
    'minimal_Clifford_module_dimension':65536,
    'exact_primitive_scalar_rank':23276,
    'exact_primitive_scalar_kernel_dimension':42260,
    'complete_integer_kernel_basis_exported':True,
    'cubic_projector_identity_A3_equals_cA':False,
    'graviton_gravitino_gauge_ward_rows':180224,
    'relative_spin_connection_verified':True,
    'overall_graviton_gravitino_cubic_normalization_fixed':False,
    'all_cubic_susy_sectors_verified':False,
    'local_superfield_reduction_certified':False,
    'irreducibility_proved': False,
    'artifacts': dict(sorted(records.items())),
}
output = ROOT / 'results/primitive_scalar_kernel_and_gravitino_cubic_v1/report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('PRIMITIVE_KERNEL_AND_GRAVITINO_CUBIC_SEALED', bind(output), 'artifacts', len(value['artifacts']))
