#!/usr/bin/env python3
"""Seal the cyclic curved component lift and its zero-momentum resolution."""
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FAMILIES = {
    'component_susy_euler_polynomial_v1': 1,
    'component_euler_reference_join_v1': 1,
    'component_momentum_cubic_coherence_v1': 1,
    'component_susy_gauge_polynomial_v1': 1,
    'component_boson_closure_gauge_homotopy_v1': 1,
    'component_fermion_closure_euler_homotopy_v1': 1,
    'component_reducibility_closure_homotopy_v1': 1,
    'pure_spinor_component_global_products_v1': 1,
    'pure_spinor_minimal_generator_rank_v1': 1,
}

MODES = {'memcheck', 'synccheck', 'device', 'replay'}
records = {}
cache = {}


def sha(p):
    st = p.stat()
    key = (st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns)
    if key not in cache:
        with p.open('rb') as f:
            digest = hashlib.file_digest(f, 'sha256').hexdigest()
        after = p.stat()
        if key != (after.st_dev, after.st_ino, after.st_size, after.st_mtime_ns, after.st_ctime_ns):
            raise ValueError('Artifact changed while hashing: ' + str(p))
        cache[key] = digest
    return cache[key]


def bind(p, expected=None):
    digest = sha(p)
    if expected is not None and digest != expected:
        raise ValueError('Artifact hash mismatch: ' + str(p))
    name = str(p.relative_to(ROOT))
    if name in records and records[name] != digest:
        raise ValueError('Conflicting artifact binding: ' + name)
    records[name] = digest


results = {}
for family, groups_expected in FAMILIES.items():
    folder = ROOT / 'results' / family
    report = folder / 'validation_report.json'
    value = json.loads(report.read_text())
    if value.get('passed') is not True or len(value['stages']) != 4*groups_expected:
        raise ValueError('Incomplete validation: ' + family)
    bind(report)
    for name, expected in value['source_and_binary_hashes'].items():
        bind(ROOT / name, expected)
    groups = {}
    for stage in value['stages']:
        mode = stage['mode']
        key = (stage.get('source'), stage.get('copy', 1))
        group = groups.setdefault(key, {})
        if mode not in MODES or mode in group:
            raise ValueError('Unexpected or duplicated validation mode')
        stem = f'{key[0]}_copy{key[1]}_{mode}' if key[0] else mode
        p = folder / (stem + '.json')
        payload = folder / (stem + '.json.bin')
        log = folder / (stem + '.log')
        bind(p, stage['report_sha256'])
        bind(payload, stage['payload_sha256'])
        bind(log, stage['log_sha256'])
        current = json.loads(p.read_text())
        if current.get('passed') is not True:
            raise ValueError('Failed device report')
        if 'result' in stage and current != stage['result']:
            raise ValueError('Nested report mismatch')
        if mode in ('memcheck', 'synccheck') and 'ERROR SUMMARY: 0 errors' not in log.read_text():
            raise ValueError('Missing full sanitizer receipt')
        if 'plan_sha256' in stage:
            bind(folder / (stem + '.json.plan.bin'), stage['plan_sha256'])
        if stage.get('converted_source15_sha256'):
            bind(folder / (stem + '.json.source15.i64le'), stage['converted_source15_sha256'])
        group[mode] = (current, stage['payload_sha256'], stage.get('plan_sha256'), stage.get('converted_source15_sha256'))
    if len(groups) != groups_expected:
        raise ValueError('Wrong validation group count')
    for group in groups.values():
        if set(group) != MODES or any(v != group['memcheck'] for v in group.values()):
            raise ValueError('Nonidentical replay')
    results[family] = next(iter(groups.values()))['memcheck'][0]
    print(f'{family}: {len(value["stages"])} stages and all bindings passed', flush=True)

global_result = results['pure_spinor_component_global_products_v1']
rank = results['pure_spinor_minimal_generator_rank_v1']
symmetry = results['component_reducibility_closure_homotopy_v1']
if (not global_result['global_polynomial_products_verified']
        or global_result['nonzero'] != [0]*6
        or global_result['wrong_relative_sign_controls'] != 1093440):
    raise ValueError('Global polynomial product premise')
if (not rank['minimal_generator_independence_verified']
        or not rank['ideal_match_verified']
        or rank['ranks'] != [11,66,32,1255,352,352,231,7424,66,11,1]):
    raise ValueError('Minimal-generator premise')
if symmetry['J_symmetry_bad'] or symmetry['coefficient_checks'][-1] != 65421312:
    raise ValueError('Central transpose premise')
basis_folder = ROOT / 'results/h_spinor_1760_physical_join_v1'
basis_report = basis_folder / 'report.json'
basis = json.loads(basis_report.read_text())
if not basis['passed']:
    raise ValueError('Clifford basis premise')
bind(basis_report)
for item in basis['sources'] + basis['historical_sources'] + basis['artifacts']:
    bind(ROOT / item['path'], item['sha256'])
bind(basis_folder / 'physical_join', basis['binary_sha256'])
basis_result = json.loads((basis_folder / 'device_report.json').read_text())
for key in ('Lorentz_Clifford_residuals', 'charge_bilinear_residuals', 'basis_inverse_residuals'):
    if basis_result[key]:
        raise ValueError('Invalid Clifford convention')
premise_path = ROOT / 'results/pure_spinor_source_preflight_v1/minimal_resolution_published_premise.json'
premise = json.loads(premise_path.read_text())
expected_betti = [[[0,1]],[[2,11]],[[4,66]],[[5,32],[6,231]],[[7,352]],[[9,352]],[[10,231],[11,32]],[[12,66]],[[14,11]],[[16,1]]]
if premise['graded_betti'] != expected_betti or not premise['all_other_betti_zero']:
    raise ValueError('Published graded-resolution premise')
bind(premise_path)
bind(ROOT / premise['local_pdf'], premise['sha256'])
bind(ROOT / 'docs/adynkra-11d-pure-spinor-finite-comparison-20260912.md')
bind(Path(__file__).resolve())
momentum = results['component_momentum_cubic_coherence_v1']
if (not momentum['momentum_cubic_coherence_verified'] or momentum['nonzero']
        or momentum['coefficient_checks'] != 15205344
        or momentum['expected_checks'] != 15205344
        or momentum['wrong_sign_controls'] != 702784):
    raise ValueError('Momentum cubic coherence premise')
reference = results['component_euler_reference_join_v1']
if reference['reference_coefficient_checks'] != 4884770 or reference['gauge_coefficient_checks'] != 5103780:
    raise ValueError('Euler and gauge-complex premise')
if results['component_susy_euler_polynomial_v1']['coefficient_checks'] != 171730944:
    raise ValueError('Euler compatibility premise')
prior_path = ROOT / 'results/pure_spinor_explicit_resolution_v1/report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed'] or not prior['resolution_exactness_proved_using_published_betti']:
    raise ValueError('Zero-momentum resolution premise')
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
bind(ROOT / 'docs/adynkra-11d-component-curved-lift-proof-20260912.md')
bind(ROOT / 'docs/adynkra-11d-component-bv-pairing-proof-20260912.md')
bind(ROOT / 'docs/adynkra-11d-equation-complex-binary-closure-20260912.md')
bind(ROOT / 'docs/adynkra-11d-equation-complex-transpose-extension-20260912.md')
bind(ROOT / 'docs/adynkra-11d-linear-equation-bridge-20260912.md')
value = {
    'passed': True,
    'schema': 'component-cyclic-curved-lift-v1',
    'total_component_rank': 1386,
    'even_odd_dimensions': [693,693],
    'operator': 'D=d+S q(lambda)-1/2 sum_ab lambda_a lambda_b h_ab; S_i=(-1)^i',
    'curved_identity': 'D^2=sum_abv lambda_a lambda_b (C Gamma^v)_ab p_v I',
    'all_momentum_and_charge_coefficients_verified': True,
    'maximum_charge_order_in_D': 2,
    'physical_BV_cyclicity_proved_by_bound_sign_table': True,
    'free_component_BV_action_identified': True,
    'zero_momentum_resolution_identified_by_constant_block_rescaling': True,
    'ring': 'C[p_0,...,p_10,lambda_1,...,lambda_32]',
    'augmentation_ideal': 'The eleven quadratics lambda C Gamma^a lambda',
    'free_module_ranks': [1,11,66,263,352,352,263,66,11,1],
    'graded_betti': expected_betti,
    'global_polynomial_complex_verified': True,
    'minimal_generator_ranks': rank['ranks'],
    'resolution_exactness_proved_using_published_betti': True,
    'external_completeness_premise': premise['source'],
    'external_completeness_premise_recomputed': False,
    'proof_method': 'Global chain identities, ideal match, generator independence modulo lower-degree multiples, published graded Betti table, and induction via graded Nakayama',
    'validation_families': len(FAMILIES),
    'validation_stages': 36,
    'physical_BV_pairing_joined': True,
    'spacetime_dependent_source_comparison_verified': False,
    'ordinary_scalar_U_reduction_proved': False,
    'off_shell_irreducibility_proved': False,
    'new_interacting_supergravity_formulation': False,
    'main_84_suite_index_modified': False,
    'artifacts': dict(sorted(records.items())),
}
output = ROOT / 'results/component_cyclic_curved_lift_v1/report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different existing seal')
else:
    temporary = output.with_suffix('.json.tmp')
    temporary.write_text(encoded)
    temporary.replace(output)
print('COMPONENT_CYCLIC_CURVED_LIFT_SEALED', sha(output), 'artifacts', len(records))
