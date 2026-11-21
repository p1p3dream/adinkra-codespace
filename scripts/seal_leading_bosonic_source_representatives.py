#!/usr/bin/env python3
"""Bind the leading bosonic source representatives in the fixed normalization."""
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

prior_path = ROOT / 'results/scalar_quartic_graviton_lift_obstruction_v1/report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed'] or not prior['pure_scalar_quartic_fails_undressed_graviton_lift']:
    raise ValueError('Prior comparison missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('component_graviton_source_descent_v1', 'component_graviton_source_circuit_v1'):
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
bind(ROOT / 'docs/adynkra-11d-leading-graviton-source-representative-20260913.md')
premise_path = ROOT / 'results/graviton_source_preflight_v1/published_source_premise.json'
premise = json.loads(premise_path.read_text())
bind(premise_path)
bind(ROOT / premise['path'], premise['sha256'])
bind(Path(__file__).resolve())
value = {
    'passed': True,
    'schema': 'leading-bosonic-source-representatives-v1',
    'receipt_kind': 'Artifact binding for exact GPU witnesses and written proof, not an automated formal proof checker',
    'new_gpu_validation_stages': 8,
    'graviton_descent_tensor_checks': 2363856,
    'graviton_descent_tensor_residuals': 0,
    'graviton_source_free_exterior_coefficients': 199650,
    'free_exterior_nonzero_coefficients': 1100,
    'wrong_factor_controls': 1100,
    'leading_graviton_source_coefficient': '-1/4',
    'leading_threeform_full_index_source_coefficient': '-1/6',
    'fixed_component_normalization_retained': True,
    'physical_field_charge_gamma_convention_join_to_published_source_complete': False,
    'higher_theta_derivative_comparison_complete': False,
    'source_cubic_interaction_verified': False,
    'irreducibility_proved': False,
    'artifacts': dict(sorted(records.items())),
}
output = ROOT / 'results/leading_bosonic_source_representatives_v1/report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('LEADING_BOSONIC_SOURCE_SEALED', bind(output), 'artifacts', len(value['artifacts']))
