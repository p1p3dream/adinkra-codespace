#!/usr/bin/env python3
"""Bind low-order constraint classification and known bosonic cubic checks."""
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

prior_path = ROOT / 'results/leading_bosonic_source_representatives_v1/report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed'] or not prior['fixed_component_normalization_retained']:
    raise ValueError('Prior comparison missing')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
for family in ('eleven_dimensional_threeform_cubic_benchmark_v1', 'eleven_dimensional_fourform_noether_benchmark_v1'):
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
for name in ('adynkra-11d-cubic-spinor-constraint-classification-20260913.md', 'adynkra-11d-bosonic-cubic-noether-benchmark-20260913.md'):
    bind(ROOT / 'docs' / name)
premise_path = ROOT / 'results/bosonic_cubic_preflight_v1/published_action_premise.json'
premise = json.loads(premise_path.read_text())
bind(premise_path)
bind(ROOT / premise['path'], premise['sha256'])
bind(Path(__file__).resolve())
value = {
    'passed': True,
    'schema': 'low-order-constraints-and-bosonic-cubic-v1',
    'receipt_kind': 'Artifact binding for exact GPU witnesses and written proofs, not an automated formal proof checker',
    'new_gpu_validation_stages': 8,
    'cubic_spinor_target_two_channel_ansatz_classified_analytically': True,
    'cubic_spinor_exceptional_parameters': [0, 8],
    'cubic_spinor_exceptional_simple_clifford_kernel_dimensions': [12870, 2],
    'cubic_spinor_ansatz_fails_undressed_graviton_continuation_gate': True,
    'other_cubic_tensor_channels_excluded': False,
    'known_threeform_cubic_cyclic_checks': 369600,
    'known_threeform_gauge_ward_checks': 739200,
    'fourform_stress_divergence_coefficients': 13176900,
    'chern_simons_force_support_checks': 46200,
    'isolated_threeform_BV_deformation_consistent': True,
    'reference_bosonic_action_to_existing_kinetic_scale': '-1/2',
    'reference_chern_simons_coefficient_in_existing_kinetic_normalization': '+1/12',
    'chern_simons_coupling_derived_from_linear_supersymmetry': False,
    'known_bosonic_nonlinear_action_normalization_joined_analytically': True,
    'full_einstein_cubic_coefficient_expansion_verified': False,
    'fermionic_supersymmetric_completion_verified': False,
    'transport_from_pure_spinor_source_verified': False,
    'new_equations_or_interaction_discovered': False,
    'irreducibility_proved': False,
    'artifacts': dict(sorted(records.items())),
}
output = ROOT / 'results/low_order_constraints_and_bosonic_cubic_v1/report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('LOW_ORDER_AND_BOSONIC_CUBIC_SEALED', bind(output), 'artifacts', len(value['artifacts']))
