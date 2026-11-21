#!/usr/bin/env python3
"""Bind the analytic finite source map and minimal cyclic comparison."""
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

prior_path = ROOT / 'results/component_cyclic_curved_lift_v1/report.json'
prior = json.loads(prior_path.read_text())
for flag in ('passed', 'all_momentum_and_charge_coefficients_verified',
             'resolution_exactness_proved_using_published_betti',
             'zero_momentum_resolution_identified_by_constant_block_rescaling',
             'physical_BV_pairing_joined'):
    if prior.get(flag) is not True:
        raise ValueError('Missing input premise: ' + flag)
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
new_stages = 0
for family in ('finite_koszul_comparison_benchmark_v1', 'component_constant_commutant_connectivity_v1'):
    folder = ROOT / 'results' / family
    path = folder / 'validation_report.json'
    value = json.loads(path.read_text())
    if not value['passed'] or [s['mode'] for s in value['stages']] != ['memcheck', 'synccheck', 'device', 'replay']:
        raise ValueError('Unvalidated stage family')
    bind(path)
    for name, digest in value['source_and_binary_hashes'].items():
        bind(ROOT / name, digest)
    for stage in value['stages']:
        for ext, key in (('.json', 'report_sha256'), ('.log', 'log_sha256'), ('.json.bin', 'payload_sha256')):
            bind(folder / (stage['mode'] + ext), stage[key])
        if not stage['result']['passed']:
            raise ValueError('Failed stage')
        new_stages += 1
premise_path = ROOT / 'results/pure_spinor_pairing_preflight_v1/published_pairing_premises.json'
premise = json.loads(premise_path.read_text())
if premise['source_trace_degree'] != {'lambda': 7, 'theta': 9} or premise['nonminimal_measure_regulator_evaluated']:
    raise ValueError('Unexpected trace premise')
bind(premise_path)
for item in premise['references']:
    bind(ROOT / item['path'], item['sha256'])
for name in ('adynkra-11d-finite-koszul-comparison-20260913.md', 'adynkra-11d-source-pairing-degree-gate-20260913.md'):
    bind(ROOT / 'docs' / name)
bind(Path(__file__).resolve())
value = {
    'passed': True,
    'schema': 'finite-minimal-cyclic-source-comparison-v1',
    'receipt_kind': 'Artifact/premise binding for written mathematical arguments; not an automated formal proof checker',
    'prior_gpu_validation_stages': prior['validation_stages'],
    'new_gpu_validation_stages': new_stages,
    'finite_polynomial_chain_map_constructed_analytically': True,
    'chain_map_circuit': 'epsilon * sum(j=0..32, (-h V)^j) * i',
    'maximum_circuit_power': 32,
    'conservative_uniform_momentum_order_bound': 64,
    'momentum_localization_or_completion_required': False,
    'eleven_dimensional_comparison_coefficients_expanded': False,
    'eleven_dimensional_comparison_inverse_exported': False,
    'full_supersymmetry_equivariant_comparison_homotopies_exported': False,
    'small_sign_benchmark_prime': 65521,
    'minimal_cohomological_source_pairing_identified': True,
    'pairing_positive_momentum_degree_excluded_by_gradings': True,
    'constant_Lorentz_equivariant_graded_joint_commutant_dimension': 1,
    'source_trace_normalization': premise['normalization'],
    'nonminimal_measure_regulator_evaluated': False,
    'gravitational_coupling_normalization_computed': False,
    'published_duality_premise': premise['duality_theorem'],
    'ordinary_scalar_U_reduction_proved': False,
    'irreducibility_proved': False,
    'new_nonlinear_supergravity_theory': False,
    'main_84_suite_index_modified': False,
    'artifacts': dict(sorted(records.items())),
}
output = ROOT / 'results/finite_minimal_cyclic_source_comparison_v1/report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('FINITE_MINIMAL_CYCLIC_SOURCE_SEALED', bind(output), 'artifacts', len(value['artifacts']))
