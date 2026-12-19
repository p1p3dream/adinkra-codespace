#!/usr/bin/env python3
"""Bind the complete primitive scalar PBW Clifford matrix."""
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

prior_path = ROOT / 'results/primitive_degree16_scalar_v1/sealed_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('primitive_scalar_pbw_v2',):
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
bind(ROOT / 'docs/adynkra-11d-primitive-scalar-pbw-contract-20260913.md')
bind(ROOT / 'docs/adynkra-11d-primitive-scalar-pbw-proof-20260913.md')
bind(Path(__file__).resolve())
result = json.loads((ROOT / 'results/primitive_scalar_pbw_v2/device.json').read_text())
if result['bad'] or result['clifford_bad'] or result['matrix_replay_bad'] or result['modular_rank'] !=23276 or result['integer_matrix_cells']!=3140062 or result['exact_kernel_certified']:
    raise ValueError('Incomplete or overstated PBW witness')
value = {
    'passed': True,
    'schema': 'primitive-scalar-pbw-v2',
    'receipt_kind': 'Artifact binding for exact GPU witnesses and written proof, not an automated formal proof checker',
    'new_gpu_validation_stages': 4,
    'full_integer_PBW_matrix_exported': True,
    'modulus':65521,
    'modular_rank':23276,
    'characteristic_zero_rank_lower_bound':23276,
    'exact_kernel_certified':False,
    'irreducibility_proved': False,
    'artifacts': dict(sorted(records.items())),
}
output = ROOT / 'results/primitive_scalar_pbw_v2/sealed_report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('PRIMITIVE_SCALAR_PBW_SEALED', bind(output), 'artifacts', len(value['artifacts']))
