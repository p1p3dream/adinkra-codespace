#!/usr/bin/env python3
"""Bind analytic source/support arguments to verified inputs and published premises."""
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
        raise ValueError('Missing prior premise: ' + flag)
bind(prior_path)
for name, digest in prior['artifacts'].items():
    bind(ROOT / name, digest)
premise_path = ROOT / 'results/pure_spinor_source_preflight_v1/derived_equivalence_published_premise.json'
premise = json.loads(premise_path.read_text())
if premise['locations'] != ['Definition3.5', 'Remark2.15', 'Remark4.2', 'Theorem4.3']:
    raise ValueError('Unexpected categorical premise')
bind(premise_path)
bind(ROOT / premise['local_pdf'], premise['sha256'])
for name in ('adynkra-11d-derived-source-augmentation-20260912.md',
             'adynkra-11d-finite-unconstrained-resolution-obstruction-20260912.md'):
    bind(ROOT / 'docs' / name)
bind(Path(__file__).resolve())
value = {
    'passed': True,
    'schema': 'derived-source-and-finite-unconstrained-support-v1',
    'receipt_kind': 'Artifact and premise binding for written mathematical proofs; not an automated formal proof checker',
    'new_gpu_validation_stages': 0,
    'preceding_gpu_validation_stages': prior['validation_stages'],
    'derived_source_comparison_proved': True,
    'comparison_map': 'CE-linear outer-scalar projection, x=c=0 evaluation, and quotient by the eleven spinor quadrics',
    'translation_contraction_series_maximum_power': 11,
    'comparison_category': 'The published local derived supermultiplet category, with fixed physical parity and ghost shifts',
    'external_categorical_premise': premise['url'],
    'source_pairing_transport_proved': False,
    'finite_polynomial_symbol_intertwiner_exported': False,
    'finite_unconstrained_superfield_resolution_class_excluded': True,
    'excluded_class': 'Thick closure under finite sums, shifts, finite cones and direct summands of finite-rank ordinary unconstrained superfields with geometric supersymmetry',
    'obstruction': 'Underlying R-module support at the augmentation origin versus the positive-dimensional gravitational-spinor support',
    'bound_on_derivative_order_needed': False,
    'arbitrary_constrained_quotients_excluded': False,
    'unbounded_resolutions_excluded': False,
    'all_common_parent_constructions_excluded': False,
    'finite_off_shell_auxiliaries_excluded': False,
    'ordinary_scalar_U_irreducibility_proved': False,
    'new_nonlinear_supergravity_theory': False,
    'main_84_suite_index_modified': False,
    'artifacts': dict(sorted(records.items())),
}
output = ROOT / 'results/derived_source_and_support_comparison_v1/report.json'
output.parent.mkdir(exist_ok=True)
encoded = json.dumps(value, indent=2) + '\n'
if output.exists():
    if output.read_text() != encoded:
        raise ValueError('Refusing to replace a different seal')
else:
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(encoded)
    tmp.replace(output)
print('DERIVED_SOURCE_SUPPORT_SEALED', bind(output), 'artifacts', len(value['artifacts']))
